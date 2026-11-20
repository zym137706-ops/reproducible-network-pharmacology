"""Contract tests for the entry-B metabolites schemas (schemas before code).

Good and bad examples for the three metabolites schemas:
metabolites_registered_row, metabolite_identities_row, metabolites_audit.
Row schemas validate TSV rows, so every column is a string; only the JSON
audit carries integer counts.
"""

from __future__ import annotations

import hashlib

import pytest
from jsonschema import Draft202012Validator

from rnp.config import load_schema

SCHEMA_NAMES = [
    "metabolites_registered_row",
    "metabolite_identities_row",
    "metabolites_audit",
]

VALIDATORS: dict[str, Draft202012Validator] = {}


def validator(name: str) -> Draft202012Validator:
    if name not in VALIDATORS:
        VALIDATORS[name] = Draft202012Validator(load_schema(name))
    return VALIDATORS[name]


def is_valid(name: str, document: dict) -> bool:
    return validator(name).is_valid(document)


def problems(name: str, document: dict) -> list[str]:
    errors = sorted(
        validator(name).iter_errors(document),
        key=lambda error: list(error.absolute_path),
    )
    return [
        f"{'/'.join(str(part) for part in error.absolute_path) or '<root>'}: {error.message}"
        for error in errors
    ]


def sha256(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


# --- builders ---------------------------------------------------------------------------------


def registered_row(**overrides) -> dict:
    row = {
        "feature_id": "f001",
        "metabolite_id": "MET0001",
        "name": "gallic acid",
        "pubchem_cid": "",
        "inchikey": "",
        "formula": "C7H6O5",
        "mz": "171.0191",
        "adduct": "[M-H]-",
        "charge": "-1",
        "ion_mode": "negative",
        "neutral_mass": "170.0215",
        "rt_seconds": "123.4",
        "msi_level": "2",
        "intensity": "1042.5",
        "sample_group": "ctrl",
        "source_record_id": "MSV000086152:1",
        "feature_status": "accepted",
        "issue_codes": "",
    }
    row.update(overrides)
    return row


def name_only_row(**overrides) -> dict:
    row = registered_row()
    row.update(
        {
            "mz": "",
            "adduct": "",
            "charge": "",
            "ion_mode": "",
            "neutral_mass": "",
            "formula": "",
            "rt_seconds": "",
            "intensity": "",
            "sample_group": "",
            "msi_level": "not_evaluated",
        }
    )
    row.update(overrides)
    return row


def identity_row(**overrides) -> dict:
    row = {
        "metabolite_id": "MET0001",
        "name": "gallic acid",
        "formula": "C7H6O5",
        "neutral_mass": "170.0215",
        "identity_status": "active",
        "n_occurrences": "3",
        "n_groups": "2",
        "issue_codes": "",
    }
    row.update(overrides)
    return row


def audit_doc(**overrides) -> dict:
    doc = {
        "schema_version": "1.0",
        "generated_by": "rnp metabolites import",
        "stage_status": "complete",
        "config": {"path": "run.yaml", "sha256": sha256("config")},
        "inputs": {
            "metabolites": {
                "path": "features.tsv",
                "sha256": sha256("features"),
                "rows": 12,
            }
        },
        "rule_versions": {"metabolite_identity": "v0.3.0-metabolite-identity"},
        "summary": {
            "occurrences": 12,
            "occurrences_accepted": 12,
            "occurrences_quarantined": 0,
            "occurrences_with_mass": 10,
            "occurrences_with_explicit_identifier": 4,
            "msi4_identifier_supplied": 2,
            "msi4_not_attempted": 1,
            "identities": 8,
            "identities_needs_review": 0,
            "errors": 0,
            "warnings": 3,
        },
        "issues": [
            {
                "level": "warning",
                "code": "msi4_not_attempted",
                "source": "metabolites",
                "row": 7,
                "metabolite_id": "MET0005",
                "message": "MSI level 4, name only: resolve will not attempt it.",
            }
        ],
        "notes": [],
        "metabolites_registered_sha256": sha256("registered"),
        "metabolite_identities_sha256": sha256("identities"),
    }
    doc.update(overrides)
    return doc


def partial_audit() -> dict:
    return audit_doc(
        stage_status="partial",
        summary={
            "occurrences": 12,
            "occurrences_accepted": 12,
            "occurrences_quarantined": 0,
            "occurrences_with_mass": 10,
            "occurrences_with_explicit_identifier": 4,
            "msi4_identifier_supplied": 2,
            "msi4_not_attempted": 1,
            "identities": 8,
            "identities_needs_review": 1,
            "errors": 1,
            "warnings": 4,
        },
        issues=[
            {
                "level": "warning",
                "code": "msi4_not_attempted",
                "source": "metabolites",
                "row": 7,
                "metabolite_id": "MET0005",
                "message": "MSI level 4, name only: resolve will not attempt it.",
            },
            {
                "level": "error",
                "code": "identity_conflict",
                "source": "metabolites",
                "row": 9,
                "metabolite_id": "MET0006",
                "message": "Occurrences disagree on neutral_mass: 354.0951 vs 382.3000.",
            },
        ],
    )


# --- structural guard --------------------------------------------------------------------------


def test_row_schemas_keep_every_column_a_string() -> None:
    for name in ("metabolites_registered_row", "metabolite_identities_row"):
        schema = load_schema(name)
        for column, spec in schema["properties"].items():
            assert spec.get("type") in (None, "string"), (name, column)


def test_schemas_declare_draft_and_id() -> None:
    for name in SCHEMA_NAMES:
        schema = load_schema(name)
        assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
        assert schema["$id"].endswith(f"/schemas/{name}.schema.json")
        assert schema["additionalProperties"] is False
        assert set(schema["required"]) <= set(schema["properties"])


# --- metabolites_registered_row ----------------------------------------------------------------

GOOD_REGISTERED = [
    pytest.param(registered_row(), id="full_negative_row"),
    pytest.param(
        registered_row(adduct="[M+Cl]-", charge="-1", ion_mode="negative"),
        id="unknown_adduct_kept_without_mass",
    ),
    pytest.param(name_only_row(), id="minimal_name_only"),
    pytest.param(
        name_only_row(msi_level="4", issue_codes="msi4_not_attempted"),
        id="name_only_msi4_not_attempted",
    ),
    pytest.param(
        registered_row(msi_level="4", issue_codes="msi4_identifier_supplied"),
        id="msi4_with_cid",
    ),
    pytest.param(registered_row(adduct="[M+H]+", charge="1", ion_mode="positive"), id="positive_h"),
    pytest.param(
        registered_row(adduct="[M+Na]+", charge="1", ion_mode="positive"),
        id="positive_na",
    ),
    pytest.param(
        registered_row(adduct="[M+NH4]+", charge="1", ion_mode="positive"),
        id="positive_nh4",
    ),
    pytest.param(
        registered_row(adduct="[M+2H]2+", charge="2", ion_mode="positive", mz="86.0131"),
        id="doubly_protonated",
    ),
    pytest.param(
        registered_row(adduct="[M+FA-H]-", charge="-1", ion_mode="negative"),
        id="formate",
    ),
    pytest.param(registered_row(formula="C2H3O2-"), id="charged_formula"),
    pytest.param(registered_row(metabolite_id="MET12345"), id="identity_with_many_digits"),
    pytest.param(registered_row(sample_group="", rt_seconds=""), id="no_group_no_rt"),
    pytest.param(
        registered_row(
            pubchem_cid="2244",
            inchikey="LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            msi_level="4",
            issue_codes="msi4_identifier_supplied",
        ),
        id="msi4_with_explicit_identifiers",
    ),
    pytest.param(
        registered_row(feature_status="quarantined", issue_codes="identity_conflict"),
        id="quarantined_identity_conflict",
    ),
    pytest.param(
        registered_row(
            feature_status="quarantined",
            msi_level="4",
            issue_codes="msi4_identifier_supplied;identity_conflict",
        ),
        id="quarantined_warning_plus_conflict",
    ),
]

BAD_REGISTERED = [
    pytest.param(registered_row(pubchem_cid="22 44"), id="pubchem_cid_with_space"),
    pytest.param(registered_row(pubchem_cid="2244a"), id="pubchem_cid_not_numeric"),
    pytest.param(registered_row(inchikey="lfqscwfljhtthz-uhfffaoysa-n"), id="inchikey_lowercase"),
    pytest.param(registered_row(inchikey="LFQSCWFLJHTTHZ-UHFFFAOYSA"), id="inchikey_missing_check"),
    pytest.param(registered_row(issue_codes="identity_conflict"), id="accepted_with_conflict"),
    pytest.param(registered_row(adduct="[M+H ]+"), id="adduct_contains_space"),
    pytest.param(
        {k: v for k, v in registered_row().items() if k != "source_record_id"},
        id="missing_column",
    ),
    pytest.param(registered_row(feature_id="f 001"), id="feature_id_with_space"),
    pytest.param(registered_row(feature_id=""), id="feature_id_empty"),
    pytest.param(registered_row(metabolite_id="met0001"), id="metabolite_id_lowercase"),
    pytest.param(registered_row(metabolite_id="MET123"), id="metabolite_id_short"),
    pytest.param(registered_row(metabolite_id=""), id="metabolite_id_empty"),
    pytest.param(registered_row(name=""), id="name_empty"),
    pytest.param(registered_row(name=" gallic acid"), id="name_leading_space"),
    pytest.param(registered_row(name="gallic\tacid"), id="name_tab"),
    pytest.param(registered_row(formula="c6h6"), id="formula_lowercase"),
    pytest.param(registered_row(formula="C6 H6"), id="formula_space"),
    pytest.param(registered_row(formula="C2H3O2--"), id="formula_double_sign"),
    pytest.param(registered_row(formula="2C6H6"), id="formula_leading_digit"),
    pytest.param(registered_row(mz="190.0191e2"), id="mz_not_a_number"),
    pytest.param(registered_row(mz="-190.0191"), id="mz_negative"),
    pytest.param(registered_row(charge=""), id="mz_with_adduct_but_no_charge"),
    pytest.param(
        registered_row(mz="", adduct="[M-H]-", charge="-1", ion_mode="negative"),
        id="adduct_without_mz",
    ),
    pytest.param(registered_row(adduct="", charge="", ion_mode=""), id="mz_without_adduct"),
    pytest.param(registered_row(adduct=""), id="ion_mode_without_adduct"),
    pytest.param(
        registered_row(adduct="[M-H]-", charge="-1", ion_mode="positive"),
        id="mode_sign_mismatch",
    ),
    pytest.param(
        registered_row(adduct="[M-H]-", charge="1", ion_mode="negative"),
        id="charge_sign_mismatch",
    ),
    pytest.param(
        registered_row(adduct="[M+2H]2+", charge="1", ion_mode="positive"),
        id="doubly_charged_wrong_charge",
    ),
    pytest.param(registered_row(charge="0"), id="charge_zero"),
    pytest.param(registered_row(charge="+1"), id="charge_plus_sign"),
    pytest.param(registered_row(charge="1.0"), id="charge_float"),
    pytest.param(registered_row(ion_mode="Positive"), id="ion_mode_capitalised"),
    pytest.param(registered_row(neutral_mass="-170.0215"), id="neutral_mass_negative"),
    pytest.param(registered_row(rt_seconds="-1"), id="rt_negative"),
    pytest.param(registered_row(intensity="-5"), id="intensity_negative"),
    pytest.param(registered_row(msi_level=""), id="msi_level_empty"),
    pytest.param(registered_row(msi_level="5"), id="msi_level_out_of_range"),
    pytest.param(registered_row(msi_level="msi2"), id="msi_level_word"),
    pytest.param(registered_row(source_record_id=""), id="source_record_id_empty"),
    pytest.param(registered_row(source_record_id="record 1"), id="source_record_id_with_space"),
    pytest.param(registered_row(feature_status="ok"), id="feature_status_unknown"),
    pytest.param(registered_row(feature_status="quarantined"), id="quarantined_without_issue"),
    pytest.param(registered_row(issue_codes="bogus_code"), id="issue_code_unknown"),
    pytest.param(
        registered_row(issue_codes="msi4_not_attempted;"),
        id="issue_code_trailing_semicolon",
    ),
    pytest.param(
        registered_row(issue_codes="msi4_not_attempted;identity_conflict"),
        id="accepted_with_warning_and_conflict",
    ),
]


@pytest.mark.parametrize("document", GOOD_REGISTERED)
def test_registered_row_good(document: dict) -> None:
    assert is_valid("metabolites_registered_row", document)


@pytest.mark.parametrize("document", BAD_REGISTERED)
def test_registered_row_bad(document: dict) -> None:
    assert not is_valid("metabolites_registered_row", document)
    assert problems("metabolites_registered_row", document)


# --- metabolite_identities_row -----------------------------------------------------------------

GOOD_IDENTITY = [
    pytest.param(identity_row(), id="active_full"),
    pytest.param(identity_row(formula="", neutral_mass="", n_groups="0"), id="active_minimal"),
    pytest.param(
        identity_row(identity_status="needs_review", issue_codes="identity_conflict"),
        id="needs_review",
    ),
    pytest.param(
        identity_row(
            identity_status="needs_review",
            issue_codes="identity_conflict",
            neutral_mass="",
        ),
        id="needs_review_empty_mass",
    ),
    pytest.param(identity_row(metabolite_id="MET00123"), id="wide_met_id"),
]

BAD_IDENTITY = [
    pytest.param(identity_row(pubchem_cid="2244"), id="extra_column"),
    pytest.param({k: v for k, v in identity_row().items() if k != "n_groups"}, id="missing_column"),
    pytest.param(identity_row(metabolite_id="met0001"), id="met_id_lowercase"),
    pytest.param(identity_row(metabolite_id="MET123"), id="met_id_three_digits"),
    pytest.param(identity_row(name=""), id="name_empty"),
    pytest.param(identity_row(formula="c7h6o5"), id="formula_lowercase"),
    pytest.param(identity_row(neutral_mass="170.0215e0"), id="neutral_mass_not_a_number"),
    pytest.param(identity_row(identity_status="review"), id="identity_status_unknown"),
    pytest.param(identity_row(identity_status=""), id="identity_status_empty"),
    pytest.param(identity_row(n_occurrences="0"), id="n_occurrences_zero"),
    pytest.param(identity_row(n_occurrences="-1"), id="n_occurrences_negative"),
    pytest.param(identity_row(n_occurrences="1.5"), id="n_occurrences_float"),
    pytest.param(identity_row(n_groups="-1"), id="n_groups_negative"),
    pytest.param(identity_row(n_groups="0.0"), id="n_groups_float"),
    pytest.param(identity_row(issue_codes="bogus"), id="issue_code_unknown"),
    pytest.param(
        identity_row(issue_codes="identity_conflict;"),
        id="issue_code_trailing_semicolon",
    ),
    pytest.param(identity_row(identity_status="needs_review"), id="needs_review_without_issue"),
    pytest.param(identity_row(issue_codes="identity_conflict"), id="active_with_conflict"),
]


@pytest.mark.parametrize("document", GOOD_IDENTITY)
def test_identity_row_good(document: dict) -> None:
    assert is_valid("metabolite_identities_row", document)


@pytest.mark.parametrize("document", BAD_IDENTITY)
def test_identity_row_bad(document: dict) -> None:
    assert not is_valid("metabolite_identities_row", document)
    assert problems("metabolite_identities_row", document)


# --- metabolites_audit --------------------------------------------------------------------------

GOOD_AUDIT = [
    pytest.param(audit_doc(), id="complete_with_warnings"),
    pytest.param(audit_doc(issues=[]), id="complete_silent"),
    pytest.param(partial_audit(), id="partial_with_conflict"),
    pytest.param(
        audit_doc(
            evidence=[
                {
                    "metabolite_id": "MET0001",
                    "feature_id": "f001",
                    "refs": ["doi:10.1/x"],
                }
            ]
        ),
        id="complete_with_evidence",
    ),
]

BAD_AUDIT = [
    pytest.param(audit_doc(unexpected=True), id="extra_key"),
    pytest.param({k: v for k, v in audit_doc().items() if k != "notes"}, id="missing_key"),
    pytest.param(audit_doc(schema_version="2.0"), id="schema_version_wrong"),
    pytest.param(audit_doc(generated_by="rnp ingest compounds"), id="generated_by_wrong"),
    pytest.param(audit_doc(stage_status="ok"), id="stage_status_unknown"),
    pytest.param(
        audit_doc(config={"path": "run.yaml", "sha256": "Z" * 64}),
        id="config_sha_not_hex",
    ),
    pytest.param(audit_doc(config={"path": "run.yaml"}), id="config_missing_sha"),
    pytest.param(audit_doc(inputs={}), id="inputs_missing_metabolites"),
    pytest.param(
        audit_doc(
            inputs={
                "metabolites": {
                    "path": "features.tsv",
                    "sha256": sha256("features"),
                    "rows": 0,
                }
            }
        ),
        id="inputs_rows_zero",
    ),
    pytest.param(
        audit_doc(
            inputs={
                "metabolites": {
                    "path": "features.tsv",
                    "sha256": sha256("features").upper(),
                    "rows": 12,
                }
            }
        ),
        id="inputs_sha_not_hex",
    ),
    pytest.param(
        audit_doc(rule_versions={"metabolite_identity": "v0.3.0"}),
        id="rule_version_no_suffix",
    ),
    pytest.param(
        audit_doc(rule_versions={"metabolite_identity": "v0.3.0-name-registry"}),
        id="rule_version_wrong_suffix",
    ),
    pytest.param(
        audit_doc(summary=audit_doc()["summary"] | {"occurrences": 0}),
        id="occurrences_zero",
    ),
    pytest.param(audit_doc(summary=audit_doc()["summary"] | {"errors": -1}), id="errors_negative"),
    pytest.param(
        audit_doc(summary=audit_doc()["summary"] | {"identities": "8"}),
        id="summary_count_as_string",
    ),
    pytest.param(
        {
            **audit_doc(),
            "summary": {
                k: v for k, v in audit_doc()["summary"].items() if k != "warnings"
            },
        },
        id="summary_missing_key",
    ),
    pytest.param(
        audit_doc(summary=audit_doc()["summary"] | {"errors": 1}),
        id="complete_with_errors",
    ),
    pytest.param(
        audit_doc(summary=audit_doc()["summary"] | {"identities_needs_review": 1}),
        id="complete_with_review",
    ),
    pytest.param(
        audit_doc(summary=audit_doc()["summary"] | {"occurrences_quarantined": 1}),
        id="complete_with_quarantine",
    ),
    pytest.param(audit_doc(issues=partial_audit()["issues"]), id="complete_with_error_issue"),
    pytest.param(audit_doc(stage_status="partial"), id="partial_without_errors"),
    pytest.param(
        audit_doc(stage_status="partial", summary=audit_doc()["summary"] | {"errors": 1}),
        id="partial_without_review",
    ),
    pytest.param(
        audit_doc(
            stage_status="partial",
            summary=audit_doc()["summary"] | {"errors": 1, "identities_needs_review": 1},
        ),
        id="partial_with_only_warnings",
    ),
    pytest.param(
        audit_doc(issues=[audit_doc()["issues"][0] | {"code": "bogus"}]),
        id="issue_unknown_code",
    ),
    pytest.param(
        audit_doc(issues=[audit_doc()["issues"][0] | {"level": "info"}]),
        id="issue_level_info",
    ),
    pytest.param(
        audit_doc(issues=[audit_doc()["issues"][0] | {"source": "compounds"}]),
        id="issue_source_wrong",
    ),
    pytest.param(audit_doc(issues=[audit_doc()["issues"][0] | {"row": 0}]), id="issue_row_zero"),
    pytest.param(
        audit_doc(issues=[audit_doc()["issues"][0] | {"message": ""}]),
        id="issue_message_empty",
    ),
    pytest.param(
        audit_doc(issues=[audit_doc()["issues"][0] | {"metabolite_id": 5}]),
        id="issue_met_id_number",
    ),
    pytest.param(audit_doc(notes=[{"message": "x"}]), id="note_missing_code"),
    pytest.param(audit_doc(metabolites_registered_sha256="ABCDEF"), id="registered_sha_not_hex"),
    pytest.param(audit_doc(evidence=[]), id="evidence_empty_array"),
    pytest.param(
        audit_doc(evidence=[{"feature_id": "f001", "refs": ["x"]}]),
        id="evidence_missing_met_id",
    ),
    pytest.param(
        audit_doc(evidence=[{"metabolite_id": "met1", "feature_id": "f1", "refs": ["x"]}]),
        id="evidence_met_id_pattern",
    ),
    pytest.param(
        audit_doc(evidence=[{"metabolite_id": "MET0001", "feature_id": "f 001", "refs": ["x"]}]),
        id="evidence_feature_id_space",
    ),
    pytest.param(
        audit_doc(evidence=[{"metabolite_id": "MET0001", "feature_id": "f001", "refs": []}]),
        id="evidence_refs_empty",
    ),
    pytest.param(
        audit_doc(evidence=[{"metabolite_id": "MET0001", "feature_id": "f001", "refs": [""]}]),
        id="evidence_ref_empty_string",
    ),
]


@pytest.mark.parametrize("document", GOOD_AUDIT)
def test_audit_good(document: dict) -> None:
    assert is_valid("metabolites_audit", document)


@pytest.mark.parametrize("document", BAD_AUDIT)
def test_audit_bad(document: dict) -> None:
    assert not is_valid("metabolites_audit", document)
    assert problems("metabolites_audit", document)
