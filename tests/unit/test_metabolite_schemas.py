"""Contract tests for the entry-B metabolites schemas (schemas before code).

Good and bad examples for the metabolites schemas: the two TSV row schemas of
the import stage, the import audit, the rules/adducts.yaml schema, and the
four artifact schemas of the resolve stage (candidate row, resolution audit,
stp_input row, compounds draft row, compound map row). Row schemas validate
TSV rows, so every column is a string; only the JSON audits carry integers.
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
    "adducts",
    "resolution_candidates_row",
    "resolution_audit",
    "stp_input_row",
    "compounds_draft_row",
    "metabolite_compound_map_row",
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
    for name in (
        "metabolites_registered_row",
        "metabolite_identities_row",
        "resolution_candidates_row",
        "stp_input_row",
        "compounds_draft_row",
        "metabolite_compound_map_row",
    ):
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


# --- builders for the resolve-stage and rules schemas -------------------------------------------

GALLIC_SMILES = "C1=C(C=C(C(=C1O)O)O)C(=O)O"
GALLIC_KEY = "LNTHITQWFMADLM-UHFFFAOYSA-N"


def candidate_row(**overrides: str) -> dict:
    row = {
        "metabolite_id": "MET0001",
        "feature_id": "f001",
        "name": "gallic acid",
        "method": "pubchem_cid",
        "msi_level": "2",
        "candidate_rank": "1",
        "pubchem_cid": "370",
        "inchikey": GALLIC_KEY,
        "smiles": GALLIC_SMILES,
        "formula": "C7H6O5",
        "neutral_mass": "170.02152329123",
        "observed_mz": "169.014246824609",
        "adduct": "[M-H]-",
        "charge": "-1",
        "ppm": "0.00",
        "mass_status": "within_tolerance",
        "candidate_status": "accepted",
        "issue_codes": "",
    }
    row.update(overrides)
    return row


def stp_input_row(**overrides: str) -> dict:
    row = {"metabolite_id": "MET0001", "name": "gallic acid", "smiles": GALLIC_SMILES}
    row.update(overrides)
    return row


def draft_row(**overrides: str) -> dict:
    row = {
        "name": "gallic acid",
        "pubchem_cid": "370",
        "smiles": GALLIC_SMILES,
        "stp_file": "",
        "submission_id": "",
        "source": "PubChem",
    }
    row.update(overrides)
    return row


def map_row(**overrides: str) -> dict:
    row = {
        "metabolite_id": "MET0001",
        "compound_id": "CMP0001",
        "name": "gallic acid",
        "stp_file": "gallic_stp.xlsx",
    }
    row.update(overrides)
    return row


def adducts_doc(**overrides) -> dict:
    document = {
        "schema_version": "1.0",
        "description": "The adducts known to the toolkit.",
        "adducts": [
            {"name": "[M+H]+", "mass_delta": 1.007276466621, "charge": 1, "ion_mode": "positive"},
            {"name": "[M-H]-", "mass_delta": -1.007276466621, "charge": -1, "ion_mode": "negative"},
            {"name": "[M+2H]2+", "mass_delta": 2.014552933242, "charge": 2, "ion_mode": "positive"},
        ],
    }
    document.update(overrides)
    return document


def adduct(name: str, mass_delta: float, charge: int, ion_mode: str, **overrides) -> dict:
    entry = {"name": name, "mass_delta": mass_delta, "charge": charge, "ion_mode": ion_mode}
    entry.update(overrides)
    return entry


def retrieval_entry(**overrides) -> dict:
    entry = {
        "retrieval_id": "R0001",
        "kind": "cid_property",
        "url": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/370/property/Title/JSON",
        "retrieved_at": "2026-01-15T12:00:00Z",
        "http_status": 200,
        "outcome": "ok",
        "sha256": sha256("response body"),
        "size": 4213,
        "cache_file": "cid_property/" + "a" * 64 + "/" + "b" * 64 + ".json",
    }
    entry.update(overrides)
    return entry


def evidence_entry(**overrides) -> dict:
    entry = {
        "metabolite_id": "MET0001",
        "name": "gallic acid",
        "method": "pubchem_cid",
        "query": "370",
        "candidates": [
            {
                "candidate_rank": 1,
                "pubchem_cid": 370,
                "inchikey": GALLIC_KEY,
                "smiles": GALLIC_SMILES,
                "formula": "C7H6O5",
                "title": "Gallic acid",
                "neutral_mass": "170.02152329123",
                "same_key_cids": [370],
            }
        ],
        "retrieval_ids": ["R0001"],
        "mass_checks": [
            {
                "feature_id": "f001",
                "candidate_rank": "1",
                "observed_mz": "169.014246824609",
                "adduct": "[M-H]-",
                "charge": "-1",
                "theoretical_mz": "169.014246825379",
                "ppm": "0.00",
                "mass_status": "within_tolerance",
            }
        ],
    }
    entry.update(overrides)
    return entry


def resolution_audit_doc(**overrides) -> dict:
    document = {
        "schema_version": "1.0",
        "generated_by": "rnp structures resolve",
        "stage_status": "complete",
        "config": {"path": "run.yaml", "sha256": sha256("run.yaml")},
        "inputs": {
            "metabolites_registered": {
                "path": "results/r1_metabolites/metabolites_registered.tsv",
                "sha256": sha256("registered"),
                "rows": 2,
            },
            "metabolite_identities": {
                "path": "results/r1_metabolites/metabolite_identities.tsv",
                "sha256": sha256("identities"),
                "rows": 1,
            },
            "metabolites_audit": {
                "path": "results/r1_metabolites/metabolites_audit.json",
                "sha256": sha256("audit"),
            },
            "metabolites_manifest": {
                "path": "results/r1_metabolites/run_manifest.json",
                "sha256": sha256("manifest"),
            },
        },
        "lookup": {
            "service": "PubChem PUG REST",
            "root_url": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound",
            "tolerance_ppm": 10,
            "min_interval_seconds": 0.2,
            "user_agent": "rnp/0.3 (+https://github.com/zym137706-ops/reproducible-network-pharmacology)",
            "cache_dir": "data/cache/pubchem/",
        },
        "rule_versions": {
            "metabolite_identity": "v0.3.0-metabolite-identity",
            "adduct_rules": "1.0",
            "structure_resolution": "v0.3.0-structure-resolution",
        },
        "toolkit": {"name": "rdkit", "version": "2026.03.1"},
        "summary": {
            "identities": 1,
            "occurrences": 2,
            "identities_accepted": 1,
            "identities_needs_review": 0,
            "identities_msi4_not_attempted": 0,
            "occurrences_accepted": 2,
            "occurrences_needs_review": 0,
            "occurrences_msi4_not_attempted": 0,
            "ambiguous_structures": 0,
            "mass_mismatches": 0,
            "mass_not_evaluable": 0,
            "requests": 1,
            "errors": 0,
            "warnings": 1,
        },
        "issues": [
            {
                "level": "warning",
                "code": "msi4_identifier_supplied",
                "source": "structures",
                "row": 1,
                "metabolite_id": "MET0001",
                "message": "CID 370 was supplied on the input row; the lookup confirmed it.",
            }
        ],
        "notes": [
            {
                "code": "name_search_scope",
                "message": "A PubChem name search returns the CIDs filed under exactly that name.",
            }
        ],
        "retrievals": [retrieval_entry()],
        "evidence": [evidence_entry()],
        "resolution_candidates_sha256": sha256("candidates"),
        "stp_input_sha256": sha256("stp"),
        "compounds_draft_sha256": sha256("draft"),
    }
    document.update(overrides)
    return document


def partial_resolution_audit(**overrides) -> dict:
    document = resolution_audit_doc()
    document["stage_status"] = "partial"
    document["summary"] = (
        document["summary"]
        | {
            "identities_accepted": 0,
            "identities_needs_review": 1,
            "occurrences_accepted": 0,
            "occurrences_needs_review": 2,
            "errors": 1,
            "warnings": 0,
        }
    )
    document["issues"] = [
        {
            "level": "error",
            "code": "mass_mismatch",
            "source": "structures",
            "row": 1,
            "metabolite_id": "MET0001",
            "message": "30.00 ppm from the theoretical value (tolerance 10 ppm).",
        }
    ]
    document.update(overrides)
    return document


# --- resolution_candidates_row ------------------------------------------------------------------

GOOD_CANDIDATE = [
    pytest.param(candidate_row(), id="accepted_explicit_cid"),
    pytest.param(
        candidate_row(method="name_search", msi_level="4", issue_codes="msi4_identifier_supplied"),
        id="accepted_name_search_msi4",
    ),
    pytest.param(
        candidate_row(
            mass_status="mass_not_evaluable",
            issue_codes="mass_not_evaluable",
            observed_mz="",
            adduct="",
            charge="",
            ppm="",
        ),
        id="accepted_without_a_comparable_mass",
    ),
    pytest.param(
        candidate_row(
            candidate_status="msi4_not_attempted",
            method="",
            msi_level="4",
            candidate_rank="",
            pubchem_cid="",
            inchikey="",
            smiles="",
            neutral_mass="",
            observed_mz="",
            adduct="",
            charge="",
            ppm="",
            mass_status="not_evaluated",
            issue_codes="msi4_not_attempted",
        ),
        id="msi4_not_attempted",
    ),
    pytest.param(
        candidate_row(
            candidate_status="name_not_found",
            method="name_search",
            candidate_rank="",
            pubchem_cid="",
            inchikey="",
            smiles="",
            neutral_mass="",
            observed_mz="",
            adduct="",
            charge="",
            ppm="",
            mass_status="not_evaluated",
            issue_codes="name_not_found",
        ),
        id="name_not_found",
    ),
    pytest.param(
        candidate_row(
            candidate_status="identifier_conflict",
            candidate_rank="",
            smiles="",
            neutral_mass="",
            observed_mz="",
            adduct="",
            charge="",
            ppm="",
            mass_status="not_evaluated",
            issue_codes="identifier_conflict",
        ),
        id="identifier_conflict",
    ),
    pytest.param(
        candidate_row(
            candidate_status="ambiguous_structure",
            method="name_search",
            candidate_rank="2",
            mass_status="mass_mismatch",
            ppm="30.00",
            issue_codes="ambiguous_structure;mass_mismatch",
        ),
        id="ambiguous_rank_2",
    ),
    pytest.param(candidate_row(metabolite_id="MET12345"), id="wide_met_id"),
    pytest.param(candidate_row(ppm="30.00", issue_codes=""), id="ppm_present"),
]

BAD_CANDIDATE = [
    pytest.param(candidate_row(smiles=""), id="accepted_without_smiles"),
    pytest.param(candidate_row(candidate_rank="2"), id="accepted_with_rank_2"),
    pytest.param(candidate_row(neutral_mass=""), id="accepted_without_mass"),
    pytest.param(candidate_row(ppm=""), id="within_tolerance_without_ppm"),
    pytest.param(
        candidate_row(mass_status="mass_mismatch", ppm="30.00", issue_codes=""),
        id="mismatch_without_issue_code",
    ),
    pytest.param(
        candidate_row(mass_status="mass_mismatch", ppm="30.00", issue_codes="mass_mismatch"),
        id="mismatch_marked_accepted",
    ),
    pytest.param(
        candidate_row(mass_status="not_evaluated", candidate_status="accepted", ppm=""),
        id="not_evaluated_marked_accepted",
    ),
    pytest.param(
        candidate_row(
            candidate_status="msi4_not_attempted",
            method="",
            msi_level="4",
            candidate_rank="",
            pubchem_cid="",
            inchikey="",
            smiles="",
            neutral_mass="",
            observed_mz="",
            adduct="",
            charge="",
            ppm="",
            mass_status="not_evaluated",
            issue_codes="msi4_identifier_supplied",
        ),
        id="msi4_row_with_wrong_code",
    ),
    pytest.param(
        candidate_row(
            candidate_status="name_not_found",
            method="pubchem_cid",
            candidate_rank="",
            mass_status="not_evaluated",
            issue_codes="name_not_found",
            observed_mz="",
            adduct="",
            charge="",
            smiles="",
            neutral_mass="",
            ppm="",
        ),
        id="name_not_found_via_cid_method",
    ),
    pytest.param(
        candidate_row(
            candidate_status="identifier_conflict",
            issue_codes="",
            candidate_rank="",
            mass_status="not_evaluated",
            observed_mz="",
            adduct="",
            charge="",
            smiles="",
            neutral_mass="",
            ppm="",
        ),
        id="conflict_without_issue_code",
    ),
    pytest.param(
        candidate_row(
            candidate_status="ambiguous_structure",
            candidate_rank="",
            method="name_search",
            issue_codes="ambiguous_structure",
        ),
        id="ambiguous_without_rank",
    ),
    pytest.param(candidate_row(candidate_status="rejected"), id="status_unknown"),
    pytest.param(
        {k: v for k, v in candidate_row().items() if k != "issue_codes"},
        id="missing_column",
    ),
    pytest.param({**candidate_row(), "extra": "x"}, id="extra_column"),
    pytest.param(candidate_row(inchikey=GALLIC_KEY.lower()), id="inchikey_lowercase"),
    pytest.param(candidate_row(msi_level="5"), id="msi_level_out_of_range"),
    pytest.param(candidate_row(ppm="-1.00"), id="ppm_negative"),
    pytest.param(candidate_row(charge="0"), id="charge_zero"),
    pytest.param(candidate_row(issue_codes="identity_conflict"), id="accepted_with_conflict"),
    pytest.param(candidate_row(name=" gallic acid"), id="name_leading_space"),
]


@pytest.mark.parametrize("document", GOOD_CANDIDATE)
def test_candidate_row_good(document: dict) -> None:
    assert is_valid("resolution_candidates_row", document)


@pytest.mark.parametrize("document", BAD_CANDIDATE)
def test_candidate_row_bad(document: dict) -> None:
    assert not is_valid("resolution_candidates_row", document)
    assert problems("resolution_candidates_row", document)


# --- resolution_audit ---------------------------------------------------------------------------

GOOD_RESOLUTION_AUDIT = [
    pytest.param(resolution_audit_doc(), id="complete_with_warning"),
    pytest.param(
        resolution_audit_doc(
            issues=[],
            summary=resolution_audit_doc()["summary"] | {"warnings": 0},
        ),
        id="complete_silent",
    ),
    pytest.param(partial_resolution_audit(), id="partial_with_mismatch"),
    pytest.param(
        resolution_audit_doc(
            retrievals=[
                retrieval_entry(),
                retrieval_entry(
                    retrieval_id="R0002",
                    kind="name_cids",
                    url="https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/gallic%20acid/cids/JSON",
                    outcome="not_found",
                    http_status=404,
                    size=0,
                ),
            ]
        ),
        id="complete_with_two_retrievals",
    ),
    pytest.param(
        resolution_audit_doc(evidence=[evidence_entry(method="name_search", query="gallic acid")]),
        id="name_search_evidence",
    ),
]

BAD_RESOLUTION_AUDIT = [
    pytest.param(resolution_audit_doc(schema_version="2.0"), id="schema_version_wrong"),
    pytest.param(
        resolution_audit_doc(generated_by="rnp metabolites import"), id="generated_by_wrong"
    ),
    pytest.param(resolution_audit_doc(stage_status="ok"), id="stage_status_unknown"),
    pytest.param(resolution_audit_doc(unexpected=True), id="extra_key"),
    pytest.param(
        {k: v for k, v in resolution_audit_doc().items() if k != "stp_input_sha256"},
        id="missing_key",
    ),
    pytest.param(
        resolution_audit_doc(config={"path": "run.yaml", "sha256": "Z" * 64}),
        id="config_sha_not_hex",
    ),
    pytest.param(
        resolution_audit_doc(lookup=resolution_audit_doc()["lookup"] | {"tolerance_ppm": 0}),
        id="tolerance_ppm_zero",
    ),
    pytest.param(
        resolution_audit_doc(lookup=resolution_audit_doc()["lookup"] | {"tolerance_ppm": 101}),
        id="tolerance_ppm_over_100",
    ),
    pytest.param(
        resolution_audit_doc(
            lookup=resolution_audit_doc()["lookup"] | {"min_interval_seconds": 0}
        ),
        id="min_interval_zero",
    ),
    pytest.param(
        resolution_audit_doc(
            rule_versions={
                "metabolite_identity": "v0.3.0-metabolite-identity",
                "adduct_rules": "1.0",
                "structure_resolution": "v0.3.0",
            }
        ),
        id="structure_resolution_no_suffix",
    ),
    pytest.param(
        resolution_audit_doc(
            rule_versions={
                "metabolite_identity": "v0.3.0-metabolite-identity",
                "adduct_rules": "v1.0",
                "structure_resolution": "v0.3.0-structure-resolution",
            }
        ),
        id="adduct_rules_with_v",
    ),
    pytest.param(
        resolution_audit_doc(toolkit={"name": "openbabel", "version": "3"}),
        id="toolkit_name_wrong",
    ),
    pytest.param(
        {
            **resolution_audit_doc(),
            "summary": {
                k: v for k, v in resolution_audit_doc()["summary"].items() if k != "requests"
            },
        },
        id="summary_missing_key",
    ),
    pytest.param(
        resolution_audit_doc(summary=resolution_audit_doc()["summary"] | {"errors": -1}),
        id="errors_negative",
    ),
    pytest.param(
        resolution_audit_doc(summary=resolution_audit_doc()["summary"] | {"requests": "1"}),
        id="requests_as_string",
    ),
    pytest.param(
        resolution_audit_doc(
            summary=resolution_audit_doc()["summary"] | {"identities_needs_review": 1}
        ),
        id="complete_with_review",
    ),
    pytest.param(
        resolution_audit_doc(stage_status="partial"), id="partial_without_review"
    ),
    pytest.param(
        resolution_audit_doc(
            issues=[resolution_audit_doc()["issues"][0] | {"code": "bogus"}]
        ),
        id="warning_code_unknown",
    ),
    pytest.param(
        resolution_audit_doc(issues=[resolution_audit_doc()["issues"][0] | {"level": "info"}]),
        id="issue_level_info",
    ),
    pytest.param(
        resolution_audit_doc(
            issues=[resolution_audit_doc()["issues"][0] | {"source": "metabolites"}]
        ),
        id="issue_source_wrong",
    ),
    pytest.param(
        resolution_audit_doc(issues=[resolution_audit_doc()["issues"][0] | {"row": 0}]),
        id="issue_row_zero",
    ),
    pytest.param(
        resolution_audit_doc(
            issues=[
                resolution_audit_doc()["issues"][0]
                | {"level": "error", "code": "mass_mismatch"}
            ]
        ),
        id="complete_with_error_issue",
    ),
    pytest.param(
        resolution_audit_doc(retrievals=[retrieval_entry(kind="name")]), id="retrieval_kind_unknown"
    ),
    pytest.param(
        resolution_audit_doc(retrievals=[retrieval_entry(outcome="error")]),
        id="retrieval_outcome_unknown",
    ),
    pytest.param(
        resolution_audit_doc(retrievals=[retrieval_entry(retrieval_id="R1")]),
        id="retrieval_id_short",
    ),
    pytest.param(
        resolution_audit_doc(retrievals=[retrieval_entry(url="https://example.com/cid/370/JSON")]),
        id="retrieval_url_wrong_host",
    ),
    pytest.param(
        resolution_audit_doc(retrievals=[retrieval_entry(retrieved_at="2026-01-15 12:00:00")]),
        id="retrieved_at_not_iso",
    ),
    pytest.param(
        resolution_audit_doc(retrievals=[retrieval_entry(sha256="ABCDEF")]),
        id="retrieval_sha_not_hex",
    ),
    pytest.param(
        resolution_audit_doc(
            evidence=[{k: v for k, v in evidence_entry().items() if k != "mass_checks"}]
        ),
        id="evidence_missing_mass_checks",
    ),
    pytest.param(
        resolution_audit_doc(
            evidence=[
                evidence_entry(
                    candidates=[
                        {
                            k: v
                            for k, v in evidence_entry()["candidates"][0].items()
                            if k != "title"
                        }
                    ]
                )
            ]
        ),
        id="candidate_missing_title",
    ),
    pytest.param(
        resolution_audit_doc(
            evidence=[
                evidence_entry(
                    candidates=[
                        evidence_entry()["candidates"][0] | {"candidate_rank": 0}
                    ]
                )
            ]
        ),
        id="candidate_rank_zero",
    ),
    pytest.param(
        resolution_audit_doc(evidence=[evidence_entry(mass_checks=[
            evidence_entry()["mass_checks"][0] | {"mass_status": "bogus"}
        ])]),
        id="mass_check_status_unknown",
    ),
    pytest.param(
        resolution_audit_doc(evidence=[evidence_entry(mass_checks=[
            evidence_entry()["mass_checks"][0] | {"candidate_rank": "0"}
        ])]),
        id="mass_check_rank_zero",
    ),
    pytest.param(
        resolution_audit_doc(inputs={
            k: v
            for k, v in resolution_audit_doc()["inputs"].items()
            if k != "metabolites_manifest"
        }),
        id="inputs_missing_manifest",
    ),
    pytest.param(
        resolution_audit_doc(
            inputs={
                **resolution_audit_doc()["inputs"],
                "metabolites_registered": {
                    **resolution_audit_doc()["inputs"]["metabolites_registered"],
                    "rows": 0,
                },
            }
        ),
        id="inputs_rows_zero",
    ),
]


@pytest.mark.parametrize("document", GOOD_RESOLUTION_AUDIT)
def test_resolution_audit_good(document: dict) -> None:
    assert is_valid("resolution_audit", document)


@pytest.mark.parametrize("document", BAD_RESOLUTION_AUDIT)
def test_resolution_audit_bad(document: dict) -> None:
    assert not is_valid("resolution_audit", document)
    assert problems("resolution_audit", document)


# --- stp_input_row ------------------------------------------------------------------------------

GOOD_STP_INPUT = [
    pytest.param(stp_input_row(), id="gallic"),
    pytest.param(stp_input_row(metabolite_id="MET12345", name="quercetin"), id="wide_met_id"),
]

BAD_STP_INPUT = [
    pytest.param(stp_input_row(metabolite_id="met0001"), id="met_id_lowercase"),
    pytest.param(stp_input_row(metabolite_id="MET123"), id="met_id_three_digits"),
    pytest.param(stp_input_row(name=""), id="name_empty"),
    pytest.param(stp_input_row(name=" gallic acid"), id="name_leading_space"),
    pytest.param(stp_input_row(smiles=""), id="smiles_empty"),
    pytest.param(stp_input_row(smiles="C1=CC O"), id="smiles_with_space"),
    pytest.param({k: v for k, v in stp_input_row().items() if k != "smiles"}, id="missing_column"),
    pytest.param({**stp_input_row(), "extra": "x"}, id="extra_column"),
]


@pytest.mark.parametrize("document", GOOD_STP_INPUT)
def test_stp_input_row_good(document: dict) -> None:
    assert is_valid("stp_input_row", document)


@pytest.mark.parametrize("document", BAD_STP_INPUT)
def test_stp_input_row_bad(document: dict) -> None:
    assert not is_valid("stp_input_row", document)
    assert problems("stp_input_row", document)


# --- compounds_draft_row ------------------------------------------------------------------------

GOOD_DRAFT = [
    pytest.param(draft_row(), id="without_stp_yet"),
    pytest.param(
        draft_row(stp_file="gallic_stp.xlsx", submission_id="2026-01-15"),
        id="with_stp_and_submission",
    ),
    pytest.param(draft_row(name="quercetin", pubchem_cid="5280803"), id="second_compound"),
]

BAD_DRAFT = [
    pytest.param(draft_row(source="PubChem2"), id="source_wrong"),
    pytest.param(draft_row(source=""), id="source_empty"),
    pytest.param(draft_row(pubchem_cid="370a"), id="pubchem_cid_not_numeric"),
    pytest.param(draft_row(pubchem_cid="-370"), id="pubchem_cid_negative"),
    pytest.param(draft_row(name=""), id="name_empty"),
    pytest.param(draft_row(stp_file="gallic_stp.xlsx "), id="stp_file_trailing_space"),
    pytest.param(draft_row(submission_id=" 2026"), id="submission_id_leading_space"),
    pytest.param({k: v for k, v in draft_row().items() if k != "source"}, id="missing_column"),
    pytest.param({**draft_row(), "extra": "x"}, id="extra_column"),
]


@pytest.mark.parametrize("document", GOOD_DRAFT)
def test_draft_row_good(document: dict) -> None:
    assert is_valid("compounds_draft_row", document)


@pytest.mark.parametrize("document", BAD_DRAFT)
def test_draft_row_bad(document: dict) -> None:
    assert not is_valid("compounds_draft_row", document)
    assert problems("compounds_draft_row", document)


# --- metabolite_compound_map_row ----------------------------------------------------------------

GOOD_MAP = [
    pytest.param(map_row(), id="bridged_gallic"),
    pytest.param(map_row(metabolite_id="MET12345", compound_id="CMP98765"), id="wide_ids"),
]

BAD_MAP = [
    pytest.param(map_row(stp_file=""), id="stp_file_empty"),
    pytest.param(map_row(compound_id=""), id="compound_id_empty"),
    pytest.param(map_row(compound_id="CMP 0001"), id="compound_id_with_space"),
    pytest.param(map_row(metabolite_id="met0001"), id="met_id_lowercase"),
    pytest.param(map_row(metabolite_id="MET123"), id="met_id_three_digits"),
    pytest.param(map_row(name=""), id="name_empty"),
    pytest.param(map_row(stp_file=" gallic_stp.xlsx"), id="stp_file_leading_space"),
    pytest.param({k: v for k, v in map_row().items() if k != "compound_id"}, id="missing_column"),
    pytest.param({**map_row(), "extra": "x"}, id="extra_column"),
]


@pytest.mark.parametrize("document", GOOD_MAP)
def test_map_row_good(document: dict) -> None:
    assert is_valid("metabolite_compound_map_row", document)


@pytest.mark.parametrize("document", BAD_MAP)
def test_map_row_bad(document: dict) -> None:
    assert not is_valid("metabolite_compound_map_row", document)
    assert problems("metabolite_compound_map_row", document)


# --- adducts ------------------------------------------------------------------------------------

GOOD_ADDUCTS = [
    pytest.param(adducts_doc(), id="three_adducts_with_description"),
    pytest.param(
        {k: v for k, v in adducts_doc().items() if k != "description"},
        id="without_description",
    ),
    pytest.param(
        adducts_doc(
            adducts=[
                adduct("[M+Cl]-", 34.968852682, -1, "negative"),
                adduct("[M+2Na-H]+", 45.977665595, 1, "positive"),
            ]
        ),
        id="unusual_adducts",
    ),
]

BAD_ADDUCTS = [
    pytest.param(adducts_doc(schema_version="2.0"), id="schema_version_wrong"),
    pytest.param({k: v for k, v in adducts_doc().items() if k != "adducts"}, id="missing_adducts"),
    pytest.param({**adducts_doc(), "extra": 1}, id="extra_key"),
    pytest.param(adducts_doc(description=""), id="description_empty"),
    pytest.param(adducts_doc(adducts=[]), id="adducts_empty"),
    pytest.param(
        adducts_doc(adducts=[adduct("[M+H ]+", 1.007276466621, 1, "positive")]),
        id="adduct_name_with_space",
    ),
    pytest.param(
        adducts_doc(adducts=[adduct("[M+H]+", "1.0", 1, "positive")]),
        id="mass_delta_as_string",
    ),
    pytest.param(
        adducts_doc(adducts=[adduct("[M+H]+", 1.007276466621, 0, "positive")]), id="charge_zero"
    ),
    pytest.param(
        adducts_doc(adducts=[adduct("[M+H]+", 1.007276466621, 1.5, "positive")]),
        id="charge_float",
    ),
    pytest.param(
        adducts_doc(adducts=[adduct("[M+H]+", 1.007276466621, 1, "Positive")]),
        id="ion_mode_capitalised",
    ),
    pytest.param(
        adducts_doc(adducts=[adduct("[M+H]+", 1.007276466621, -1, "positive")]),
        id="positive_with_negative_charge",
    ),
    pytest.param(
        adducts_doc(adducts=[adduct("[M-H]-", -1.007276466621, 1, "negative")]),
        id="negative_with_positive_charge",
    ),
    pytest.param(
        adducts_doc(adducts=[{"mass_delta": 1.0, "charge": 1, "ion_mode": "positive"}]),
        id="item_missing_name",
    ),
    pytest.param(
        adducts_doc(adducts=[adduct("[M+H]+", 1.007276466621, 1, "positive", extra=1)]),
        id="item_extra_key",
    ),
]


@pytest.mark.parametrize("document", GOOD_ADDUCTS)
def test_adducts_good(document: dict) -> None:
    assert is_valid("adducts", document)


@pytest.mark.parametrize("document", BAD_ADDUCTS)
def test_adducts_bad(document: dict) -> None:
    assert not is_valid("adducts", document)
    assert problems("adducts", document)
