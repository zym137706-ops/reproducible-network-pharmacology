"""``run_metabolites_import``: identities, occurrences, quarantine and determinism.

The stage is offline: no test here touches the network (ADR-0005).
"""

from __future__ import annotations

import json

import pytest
from metabolites_support import (
    MZ_GALLIC_MH_MINUS,
    NEUTRAL_GALLIC,
    feature_row,
    write_config,
    write_features,
)

from rnp.config import load_config
from rnp.errors import InputError, SchemaViolation
from rnp.io.tables import read_table
from rnp.metabolites import stage
from rnp.metabolites.stage import run_metabolites_import
from rnp.provenance import sha256_file


def setup(tmp_path, rows):
    features = write_features(tmp_path, rows)
    return load_config(write_config(tmp_path, features))


# --- happy path ----------------------------------------------------------------------------------
def test_a_clean_table_completes(tmp_path):
    config = setup(
        tmp_path,
        [
            feature_row("f001", "gallic acid"),
            feature_row(
                "f002",
                "gallic acid",
                mz="171.028799757851",
                adduct="[M+H]+",
                charge="1",
                ion_mode="positive",
                sample_group="treated",
            ),
            feature_row(
                "f003",
                "acetic acid",
                formula="C2H4O2",
                mz="",
                adduct="",
                charge="",
                ion_mode="",
            ),
        ],
    )
    summary = run_metabolites_import(config, run_id="r1")
    assert summary["status"] == "ok"
    assert summary["stage_status"] == "complete"
    assert summary["quarantine"] == []
    assert summary["summary"]["occurrences"] == 3
    assert summary["summary"]["identities"] == 2
    assert summary["summary"]["occurrences_with_mass"] == 2

    run_dir = tmp_path / "results" / "r1_metabolites"
    assert sorted(path.name for path in run_dir.iterdir()) == [
        "metabolite_identities.tsv",
        "metabolites_audit.json",
        "metabolites_registered.tsv",
        "run_manifest.json",
    ]

    registered = read_table(run_dir / "metabolites_registered.tsv")
    assert [row["metabolite_id"] for row in registered] == ["MET0001", "MET0001", "MET0002"]
    assert all(row["feature_status"] == "accepted" for row in registered)
    assert all(row["issue_codes"] == "" for row in registered)
    # the canonical neutral mass lands on every occurrence that has one
    assert registered[0]["neutral_mass"] == NEUTRAL_GALLIC
    assert registered[1]["neutral_mass"] == NEUTRAL_GALLIC
    assert registered[2]["neutral_mass"] == ""

    identities = read_table(run_dir / "metabolite_identities.tsv")
    assert [row["metabolite_id"] for row in identities] == ["MET0001", "MET0002"]
    assert identities[0]["neutral_mass"] == NEUTRAL_GALLIC
    assert identities[0]["identity_status"] == "active"
    assert identities[1]["neutral_mass"] == ""  # no mass anywhere on the rows

    audit = json.loads((run_dir / "metabolites_audit.json").read_text(encoding="utf-8"))
    assert audit["stage_status"] == "complete"
    assert audit["generated_by"] == "rnp metabolites import"
    assert audit["rule_versions"] == {"metabolite_identity": "v0.3.0-metabolite-identity"}
    assert audit["inputs"]["metabolites"]["rows"] == 3
    assert audit["metabolites_registered_sha256"] == sha256_file(
        run_dir / "metabolites_registered.tsv"
    )

    manifest = json.loads((run_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["command"] == "metabolites import"
    assert manifest["stage_status"] == "complete"


def test_two_adducts_of_one_name_share_one_identity(tmp_path):
    config = setup(
        tmp_path,
        [
            feature_row("f001", "gallic acid"),
            feature_row(
                "f002",
                "gallic acid",
                mz="171.028799757851",
                adduct="[M+H]+",
                charge="1",
                ion_mode="positive",
                sample_group="treated",
            ),
        ],
    )
    summary = run_metabolites_import(config, run_id="r1")
    assert summary["summary"]["identities"] == 1
    identities = read_table(tmp_path / "results" / "r1_metabolites" / "metabolite_identities.tsv")
    row = identities[0]
    assert (row["n_occurrences"], row["n_groups"]) == ("2", "2")


def test_casefold_groups_names_across_cases(tmp_path):
    config = setup(
        tmp_path,
        [
            feature_row("f001", "Gallic Acid"),
            feature_row("f002", "GALLIC   acid", sample_group="treated"),
        ],
    )
    summary = run_metabolites_import(config, run_id="r1")
    assert summary["summary"]["identities"] == 1
    assert summary["summary"]["occurrences"] == 2


def test_the_identity_never_splits_across_sample_groups(tmp_path):
    config = setup(
        tmp_path,
        [
            feature_row("f001", "gallic acid", sample_group="ctrl"),
            feature_row("f002", "gallic acid", sample_group="treated"),
            feature_row("f003", "gallic acid", sample_group="qc"),
        ],
    )
    summary = run_metabolites_import(config, run_id="r1")
    assert summary["summary"]["identities"] == 1
    identities = read_table(tmp_path / "results" / "r1_metabolites" / "metabolite_identities.tsv")
    assert identities[0]["n_groups"] == "3"


# --- quarantine ----------------------------------------------------------------------------------
def test_a_formula_conflict_quarantines_the_identity(tmp_path):
    config = setup(
        tmp_path,
        [feature_row("f001", "gallic acid"), feature_row("f002", "gallic acid", formula="C7H6O6")],
    )
    summary = run_metabolites_import(config, run_id="r1")
    assert summary["stage_status"] == "partial"
    assert summary["quarantine"] == ["f001", "f002"]
    assert summary["identities_needs_review"] == ["MET0001"]

    run_dir = tmp_path / "results" / "r1_metabolites"
    registered = read_table(run_dir / "metabolites_registered.tsv")
    assert all(row["feature_status"] == "quarantined" for row in registered)
    assert all(row["issue_codes"] == "identity_conflict" for row in registered)
    identities = read_table(run_dir / "metabolite_identities.tsv")
    assert identities[0]["identity_status"] == "needs_review"
    assert identities[0]["neutral_mass"] == ""
    assert identities[0]["issue_codes"] == "identity_conflict"

    audit = json.loads((run_dir / "metabolites_audit.json").read_text(encoding="utf-8"))
    error_issues = [issue for issue in audit["issues"] if issue["level"] == "error"]
    assert len(error_issues) == 1
    assert error_issues[0]["code"] == "identity_conflict"
    assert error_issues[0]["metabolite_id"] == "MET0001"
    assert "formula C7H6O5 (row 1)" in error_issues[0]["message"]
    assert audit["summary"]["errors"] == 1

    manifest = json.loads((run_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert (manifest["stage_status"], manifest["exit_code"]) == ("partial", 3)


def test_a_mass_conflict_quarantines_the_identity(tmp_path):
    # two [M-H]- rows whose neutral masses differ by ~40 ppm (> the 10 ppm tolerance)
    other_mz = "169.021046824609"  # neutral 170.02832329123
    config = setup(
        tmp_path,
        [feature_row("f001", "gallic acid"), feature_row("f002", "gallic acid", mz=other_mz)],
    )
    summary = run_metabolites_import(config, run_id="r1")
    assert summary["stage_status"] == "partial"
    audit = json.loads(
        (tmp_path / "results" / "r1_metabolites" / "metabolites_audit.json").read_text(
            encoding="utf-8"
        )
    )
    message = audit["issues"][0]["message"]
    assert "by more than 10 ppm" in message


def test_masses_within_the_tolerance_stay_one_identity(tmp_path):
    # ~1 ppm off: the same identity, no conflict
    near_mz = "169.014416824609"  # neutral 170.02169329123, +1.0 ppm vs NEUTRAL_GALLIC
    config = setup(
        tmp_path,
        [feature_row("f001", "gallic acid"), feature_row("f002", "gallic acid", mz=near_mz)],
    )
    summary = run_metabolites_import(config, run_id="r1")
    assert summary["stage_status"] == "complete"
    assert summary["summary"]["identities"] == 1
    assert summary["summary"]["errors"] == 0


# --- msi4 and warnings ---------------------------------------------------------------------------
def test_msi4_with_an_explicit_identifier_records_the_warning(tmp_path):
    config = setup(
        tmp_path,
        [
            feature_row(
                "f001",
                "gallic acid",
                pubchem_cid="2244",
                msi_level="4",
            )
        ],
    )
    summary = run_metabolites_import(config, run_id="r1")
    assert summary["summary"]["msi4_identifier_supplied"] == 1
    assert summary["summary"]["msi4_not_attempted"] == 0
    registered = read_table(tmp_path / "results" / "r1_metabolites" / "metabolites_registered.tsv")
    assert registered[0]["issue_codes"] == "msi4_identifier_supplied"
    audit = json.loads(
        (tmp_path / "results" / "r1_metabolites" / "metabolites_audit.json").read_text(
            encoding="utf-8"
        )
    )
    assert [issue["code"] for issue in audit["issues"]] == ["msi4_identifier_supplied"]
    assert all(issue["level"] == "warning" for issue in audit["issues"])


def test_msi4_with_a_name_only_does_not_attempt_resolution(tmp_path):
    config = setup(
        tmp_path,
        [
            feature_row(
                "f001",
                "gallic acid",
                mz="",
                adduct="",
                charge="",
                ion_mode="",
                msi_level="4",
            ),
        ],
    )
    summary = run_metabolites_import(config, run_id="r1")
    assert summary["summary"]["msi4_not_attempted"] == 1
    assert summary["summary"]["msi4_identifier_supplied"] == 0
    registered = read_table(tmp_path / "results" / "r1_metabolites" / "metabolites_registered.tsv")
    assert registered[0]["issue_codes"] == "msi4_not_attempted"
    assert registered[0]["neutral_mass"] == ""


def test_an_unknown_adduct_is_kept_without_a_mass(tmp_path):
    config = setup(
        tmp_path,
        [feature_row("f001", "gallic acid", adduct="[M+K]+", ion_mode="positive", charge="1")],
    )
    summary = run_metabolites_import(config, run_id="r1")
    assert summary["stage_status"] == "complete"  # kept, not quarantined
    registered = read_table(tmp_path / "results" / "r1_metabolites" / "metabolites_registered.tsv")
    assert registered[0]["adduct"] == "[M+K]+"
    assert registered[0]["neutral_mass"] == ""
    audit = json.loads(
        (tmp_path / "results" / "r1_metabolites" / "metabolites_audit.json").read_text(
            encoding="utf-8"
        )
    )
    notes = {note["code"] for note in audit["notes"]}
    assert "unknown_adduct" in notes
    assert "identity_mass_tolerance_ppm" in notes


# --- evidence ------------------------------------------------------------------------------------
def test_evidence_refs_land_in_the_audit(tmp_path):
    config = setup(
        tmp_path,
        [feature_row("f001", "gallic acid", evidence_refs='["doi:10.1/x", "MSV000086152"]')],
    )
    run_metabolites_import(config, run_id="r1")
    audit = json.loads(
        (tmp_path / "results" / "r1_metabolites" / "metabolites_audit.json").read_text(
            encoding="utf-8"
        )
    )
    assert audit["evidence"] == [
        {"metabolite_id": "MET0001", "feature_id": "f001", "refs": ["doi:10.1/x", "MSV000086152"]}
    ]


def test_semicolon_separated_evidence_refs_are_split(tmp_path):
    config = setup(
        tmp_path,
        [feature_row("f001", "gallic acid", evidence_refs="doi:10.1/x ; MSV000086152")],
    )
    run_metabolites_import(config, run_id="r1")
    audit = json.loads(
        (tmp_path / "results" / "r1_metabolites" / "metabolites_audit.json").read_text(
            encoding="utf-8"
        )
    )
    assert audit["evidence"][0]["refs"] == ["doi:10.1/x", "MSV000086152"]


# --- rejection paths -----------------------------------------------------------------------------
def test_unusable_rows_are_rejected_and_nothing_is_written(tmp_path):
    config = setup(
        tmp_path,
        [
            feature_row("f001", "gallic acid"),
            feature_row("f001", "gallic acid"),  # duplicate feature_id
            feature_row("f002", "gallic acid", mz="169.0", adduct=""),  # partial triple
        ],
    )
    with pytest.raises(InputError) as excinfo:
        run_metabolites_import(config, run_id="r1")
    assert "unusable rows" in str(excinfo.value)
    assert any("duplicate" in line for line in excinfo.value.details)
    assert any("triple" in line for line in excinfo.value.details)
    assert not (tmp_path / "results" / "r1_metabolites").exists()


def test_a_missing_metabolites_input_is_rejected(tmp_path):
    features = write_features(tmp_path, [feature_row("f001", "gallic acid")])
    config = write_config(tmp_path, features)
    # remove the metabolites input to simulate an entry-A-only config
    text = config.read_text(encoding="utf-8")
    config.write_text(
        "\n".join(
            line
            for line in text.splitlines()
            if not line.strip().startswith("metabolites:")
        )
        + "\n",
        encoding="utf-8",
    )
    with pytest.raises(InputError, match="inputs.metabolites"):
        run_metabolites_import(load_config(config), run_id="r1")


def test_an_empty_feature_table_is_rejected(tmp_path):
    features = write_features(tmp_path, [])
    config = write_config(tmp_path, features)
    with pytest.raises(InputError, match="empty"):
        run_metabolites_import(load_config(config), run_id="r1")


def test_an_existing_run_directory_is_refused_without_force(tmp_path):
    config = setup(tmp_path, [feature_row("f001", "gallic acid")])
    assert run_metabolites_import(config, run_id="r1")["stage_status"] == "complete"
    with pytest.raises(InputError, match="already exists"):
        run_metabolites_import(config, run_id="r1")
    assert run_metabolites_import(config, run_id="r1", force=True)["stage_status"] == "complete"


# --- internal consistency ------------------------------------------------------------------------
def test_the_self_check_catches_a_tampered_summary(tmp_path, monkeypatch):
    config = setup(tmp_path, [feature_row("f001", "gallic acid")])

    original = stage._recompute_table_counts

    def corrupted(registration):
        counts = original(registration)
        counts["occurrences"] += 100
        return counts

    monkeypatch.setattr(stage, "_recompute_table_counts", corrupted)
    with pytest.raises(SchemaViolation, match="internally inconsistent"):
        run_metabolites_import(config, run_id="r1")
    assert not (tmp_path / "results" / "r1_metabolites").exists()


# --- determinism ---------------------------------------------------------------------------------
def test_tables_and_audit_are_byte_identical_across_runs(tmp_path):
    config = setup(
        tmp_path,
        [
            feature_row("f001", "gallic acid"),
            feature_row("f002", "gallic acid", sample_group="treated"),
        ],
    )
    run_metabolites_import(config, run_id="r1")
    run_dir = tmp_path / "results" / "r1_metabolites"
    first = {
        name: (run_dir / name).read_bytes()
        for name in (
            "metabolites_registered.tsv",
            "metabolite_identities.tsv",
            "metabolites_audit.json",
        )
    }
    run_metabolites_import(config, run_id="r1", force=True)
    for name, payload in first.items():
        assert (run_dir / name).read_bytes() == payload


def test_the_registered_table_echoes_explicit_identifiers_verbatim(tmp_path):
    config = setup(
        tmp_path,
        [
            feature_row(
                "f001",
                "gallic acid",
                pubchem_cid="2244",
                inchikey="LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            ),
            feature_row("f002", "unknown thing", mz="", adduct="", charge="", ion_mode=""),
        ],
    )
    run_metabolites_import(config, run_id="r1")
    registered = read_table(tmp_path / "results" / "r1_metabolites" / "metabolites_registered.tsv")
    assert registered[0]["pubchem_cid"] == "2244"
    assert registered[0]["inchikey"] == "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
    assert registered[1]["pubchem_cid"] == ""


def test_the_summary_counts_follow_from_the_tables(tmp_path):
    config = setup(
        tmp_path,
        [
            feature_row("f001", "gallic acid", pubchem_cid="2244", msi_level="4"),
            feature_row(
                "f002",
                "lactic acid",
                mz="",
                adduct="",
                charge="",
                ion_mode="",
                formula="C3H6O3",
                msi_level="4",
            ),
        ],
    )
    summary = run_metabolites_import(config, run_id="r1")
    registered = read_table(tmp_path / "results" / "r1_metabolites" / "metabolites_registered.tsv")
    assert summary["summary"]["occurrences_with_mass"] == sum(
        1 for row in registered if row["neutral_mass"]
    )
    assert summary["summary"]["occurrences_with_explicit_identifier"] == sum(
        1 for row in registered if row["pubchem_cid"] or row["inchikey"]
    )
    # the mz column echoes the input even when the mass was converted from it
    assert registered[0]["mz"] == MZ_GALLIC_MH_MINUS
