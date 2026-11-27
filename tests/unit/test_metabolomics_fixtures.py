"""End-to-end fixture tests for entry B (task book section 5).

The committed public fixtures (examples/metabolomics/fixtures) drive the
whole chain: metabolites import, structures resolve against an in-memory
PubChem (built from the frozen metabolites_identity.tsv), draft filling and
the metabolite-compound bridge through ``rnp ingest compounds
--metabolites``. The negative directories each assert the documented exit
code.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest
from compounds_support import STRUCTURE_COLUMNS, load_config
from metabolites_support import import_command, write_config
from resolve_support import FakePubChem, record, run_resolve

from rnp import cli
from rnp.analysis.compounds import run_compounds
from rnp.io.tables import read_table, write_table
from rnp.metabolites.stage import run_metabolites_import

FIXTURES = Path(__file__).resolve().parents[2] / "examples" / "metabolomics" / "fixtures"
FEATURES = FIXTURES / "features_public.tsv"
NEGATIVE = FIXTURES / "negative"
COMPOUNDS_DRAFT_COLUMNS = (
    "name",
    "pubchem_cid",
    "smiles",
    "stp_file",
    "submission_id",
    "source",
)
STAGE_FILES = (
    "metabolites_registered.tsv",
    "metabolite_identities.tsv",
    "metabolites_audit.json",
    "run_manifest.json",
)


def import_public_features(tmp_path, run_id="fx"):
    config = load_config(write_config(tmp_path, FEATURES))
    return config, run_metabolites_import(config, run_id=run_id)


def fake_pubchem() -> FakePubChem:
    """The twelve frozen compounds as an in-memory PubChem."""
    with (FIXTURES / "metabolites_identity.tsv").open(encoding="utf-8", newline="") as handle:
        frozen = list(csv.DictReader(handle, delimiter="\t"))
    records = [record(int(row["pubchem_cid"]), row["smiles"], row["name"]) for row in frozen]
    names = {row["name"]: [int(row["pubchem_cid"])] for row in frozen}
    return FakePubChem(records, names)


def negative_case_dirs():
    return sorted(path for path in NEGATIVE.iterdir() if path.is_dir())


# --- the public fixture table ---------------------------------------------------------------------
def test_the_public_fixture_imports_clean(tmp_path, capsys):
    config, summary = import_public_features(tmp_path)
    assert summary["status"] == "ok"
    assert summary["stage_status"] == "complete"
    counts = summary["summary"]
    assert counts["identities"] == 12
    assert counts["occurrences"] == 13
    assert counts["occurrences_quarantined"] == 0
    assert counts["identities_needs_review"] == 0
    assert counts["msi4_not_attempted"] == 1
    assert counts["msi4_identifier_supplied"] == 1
    assert counts["errors"] == 0
    assert counts["warnings"] == 2
    run_dir = Path(summary["run_dir"])
    identities = read_table(run_dir / "metabolite_identities.tsv")
    by_metabolite = {row["metabolite_id"]: row for row in identities}
    assert len(identities) == 12
    gallic = by_metabolite["MET0001"]
    assert gallic["name"] == "gallic acid"
    assert gallic["n_occurrences"] == "2"
    assert gallic["n_groups"] == "2"
    assert all(row["identity_status"] == "active" for row in identities)
    registered = read_table(run_dir / "metabolites_registered.tsv")
    by_feature = {row["feature_id"]: row for row in registered}
    assert by_feature["f011"]["issue_codes"] == "msi4_not_attempted"
    assert by_feature["f013"]["issue_codes"] == "msi4_identifier_supplied"
    assert "msi4_not_attempted" not in by_feature["f001"]["issue_codes"]
    assert summary["run_id"] == "fx_metabolites"


def test_the_public_fixture_import_is_deterministic(tmp_path):
    config, first = import_public_features(tmp_path)
    first_dir = Path(first["run_dir"])
    before = {name: (first_dir / name).read_bytes() for name in STAGE_FILES}
    run_metabolites_import(config, run_id="fx", force=True)
    after = {name: (first_dir / name).read_bytes() for name in STAGE_FILES}
    # the tables and the audit are byte-for-byte stable; the manifest records
    # whether the run directory was replaced, which differs by design
    tables = {name: before[name] for name in STAGE_FILES if name != "run_manifest.json"}
    assert tables == {name: after[name] for name in tables}
    first_manifest = json.loads(before["run_manifest.json"])
    second_manifest = json.loads(after["run_manifest.json"])
    del first_manifest["overwritten"], second_manifest["overwritten"]
    assert first_manifest == second_manifest


# --- the negative directories ---------------------------------------------------------------------
@pytest.mark.parametrize("case_dir", negative_case_dirs(), ids=lambda path: path.name)
def test_negative_fixtures_exit_as_documented(tmp_path, case_dir):
    expected = int((case_dir / "expected_exit.txt").read_text(encoding="utf-8").strip())
    config = write_config(tmp_path, case_dir / "features.tsv")
    assert cli.main([*import_command(config, run_id="neg")]) == expected


# --- the whole chain -----------------------------------------------------------------
def test_the_full_chain_reaches_the_compound_map(tmp_path):
    config, metabolites = import_public_features(tmp_path)
    metabolites_dir = Path(metabolites["run_dir"])
    fake = fake_pubchem()
    resolved, _sleep = run_resolve(config, metabolites_dir, fake, run_id="fx")
    assert resolved["stage_status"] == "partial"
    counts = resolved["summary"]
    assert counts["identities_accepted"] == 9
    assert counts["identities_needs_review"] == 2
    assert counts["identities_msi4_not_attempted"] == 1
    assert counts["ambiguous_structures"] == 0
    assert counts["mass_mismatches"] == 2
    structures_dir = Path(resolved["run_dir"])
    draft_path = structures_dir / "compounds_draft.tsv"
    draft = read_table(draft_path)
    assert len(draft) == 9
    filled = []
    for row in draft:
        row["stp_file"] = f"stp_{row['name'].replace(' ', '_')}.xlsx"
        row["submission_id"] = f"STP-{row['name'].replace(' ', '_')}"
        filled.append(
            {
                "name": row["name"],
                "group": "ctrl",
                "stp_file": row["stp_file"],
                "smiles": row["smiles"],
                "pubchem_cid": row["pubchem_cid"],
            }
        )
    write_table(draft_path, draft, COMPOUNDS_DRAFT_COLUMNS)
    from metabolites_support import write_config as write_metabolites_config

    # reuse the metabolites config inputs: only inputs.compounds/stp_dir change
    compounds_config = write_metabolites_config(
        tmp_path,
        FEATURES,
    )
    text = compounds_config.read_text(encoding="utf-8")
    compounds_table = tmp_path / "inputs" / "compounds.tsv"
    compounds_table.parent.mkdir(parents=True, exist_ok=True)
    write_table(compounds_table, filled, STRUCTURE_COLUMNS)
    text = text.replace(
        "compounds: unused-compounds.tsv",
        f"compounds: {compounds_table.as_posix()}",
    )
    stp_dir = (tmp_path / "inputs" / "stp").as_posix()
    text = text.replace("stp_dir: unused-stp", f"stp_dir: {stp_dir}")
    compounds_config.write_text(text, encoding="utf-8")
    result = run_compounds(
        load_config(compounds_config),
        run_id="fx3",
        metabolites_dir=structures_dir,
    )
    assert result["metabolite_compound_map"]["rows"] == 9
    mapping = read_table(structures_dir / "metabolite_compound_map.tsv")
    assert [row["metabolite_id"] for row in mapping] == [
        "MET0001",
        "MET0002",
        "MET0003",
        "MET0005",
        "MET0006",
        "MET0007",
        "MET0008",
        "MET0009",
        "MET0012",
    ]
    assert all(row["compound_id"].startswith("CMP") for row in mapping)
    audit_path = Path(result["run_dir"]) / "compounds_audit.json"
    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    assert audit["metabolite_compound_map"]["rows"] == 9


def test_the_chain_is_rerunnable_byte_for_byte(tmp_path):
    config, metabolites = import_public_features(tmp_path)
    metabolites_dir = Path(metabolites["run_dir"])
    fake = fake_pubchem()
    first, _ = run_resolve(config, metabolites_dir, fake, run_id="fx")
    structures_dir = Path(first["run_dir"])
    stage_files = (
        "resolution_candidates.tsv",
        "stp_input.tsv",
        "compounds_draft.tsv",
        "resolution_audit.json",
        "run_manifest.json",
    )
    before = {name: (structures_dir / name).read_bytes() for name in stage_files}
    run_resolve(config, metabolites_dir, fake, run_id="fx", force=True)
    after = {name: (structures_dir / name).read_bytes() for name in stage_files}
    tables = {name: before[name] for name in stage_files if name != "run_manifest.json"}
    assert tables == {name: after[name] for name in tables}
    first_manifest = json.loads(before["run_manifest.json"])
    second_manifest = json.loads(after["run_manifest.json"])
    del first_manifest["overwritten"], second_manifest["overwritten"]
    assert first_manifest == second_manifest
