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
import yaml
from compounds_support import STRUCTURE_COLUMNS, load_config
from metabolites_support import import_command, write_config
from pairs_support import DEFAULT_HGNC, HGNC_COLUMNS, export, target
from resolve_support import FakePubChem, record, run_resolve

from rnp import cli
from rnp.analysis.compounds import run_compounds
from rnp.analysis.ingest import run_ingest
from rnp.analysis.intersect import run_intersect
from rnp.config import load_schema
from rnp.io.tables import read_table, write_table
from rnp.metabolites.stage import run_metabolites_import
from rnp.pairs.review import DECISION_COLUMNS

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
    # timestamps differ when the second run crosses a second boundary; they belong to the
    # manifest and are not part of the deterministic output
    for key in ("overwritten", "started_at_utc", "finished_at_utc"):
        del first_manifest[key], second_manifest[key]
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


@pytest.mark.parametrize("legacy", [False, True])
def test_entry_b_pair_manifest_and_bridge_drift(tmp_path, legacy):
    from jsonschema import Draft202012Validator

    config, imported = import_public_features(tmp_path)
    source = Path(imported["run_dir"])
    resolved, _ = run_resolve(config, source, fake_pubchem(), run_id="pair")
    structures = Path(resolved["run_dir"])
    draft = read_table(structures / "compounds_draft.tsv")
    exports = tmp_path / "exports"
    exports.mkdir()
    for i, row in enumerate(draft):
        row.update(stp_file=f"c{i}.csv", submission_id=f"S{i}", group="all")
        (exports / row["stp_file"]).write_text(
            export(target("Synthetic", "TNF", "P01375", "0.4")), encoding="utf-8"
        )
    write_table(structures / "compounds_draft.tsv", draft, COMPOUNDS_DRAFT_COLUMNS)
    write_table(tmp_path / "compounds.tsv", draft, STRUCTURE_COLUMNS)
    write_table(tmp_path / "hgnc.tsv", DEFAULT_HGNC, HGNC_COLUMNS)
    (tmp_path / "genes.txt").write_text("TNF\n", encoding="utf-8")
    data = yaml.safe_load(config.path.read_text(encoding="utf-8"))
    data["inputs"].update(compounds="compounds.tsv", stp_dir="exports",
                          hgnc_map="hgnc.tsv", disease_genes="genes.txt")
    path = tmp_path / "registered.yaml"
    path.write_text(yaml.safe_dump(data), encoding="utf-8")
    cfg = load_config(path)
    compound_dir = Path(run_compounds(cfg, run_id="c", metabolites_dir=structures)["run_dir"])
    audit_file = compound_dir / "compounds_audit.json"
    audit = json.loads(audit_file.read_text(encoding="utf-8"))
    validator = Draft202012Validator(load_schema("compounds_audit"))
    validator.validate(audit)
    audit["metabolite_compound_map"]["sha256"] = "bad"
    assert not validator.is_valid(audit)
    if legacy:
        del audit["metabolite_compound_map"]["sha256"]
        audit_file.write_text(json.dumps(audit), encoding="utf-8")
        mf = compound_dir / "run_manifest.json"
        manifest = json.loads(mf.read_text(encoding="utf-8"))
        manifest["inputs"] = [i for i in manifest["inputs"] if Path(i["path"]).parent != structures]
        mf.write_text(json.dumps(manifest), encoding="utf-8")
    run = Path(run_ingest(cfg, run_id="pairs", compounds=compound_dir)["run_dir"])
    run_intersect(cfg, run / "targets.tsv", run / "intersect")
    args = ["pairs", "nominate", "--config", str(path), "--intersect", str(run / "intersect")]
    assert cli.main(args) == 2  # partial resolution
    args.append("--allow-partial")
    assert cli.main(args) == 3
    result = json.loads((run / "pairs/pairs_audit.json").read_text(encoding="utf-8"))
    assert result["bridge_verification"] == ("legacy_rebuild" if legacy else "manifest_and_rebuild")
    pairs = read_table(run / "pairs/candidate_pairs.tsv")
    assert len(pairs) == len(draft) and all(row["metabolite_id"] for row in pairs)
    decisions = tmp_path / "decisions.tsv"
    write_table(decisions, [], list(DECISION_COLUMNS))
    review = ["pairs", "review", "--config", str(path), "--pairs", str(run / "pairs"),
              "--decisions", str(decisions), "--allow-partial"]
    assert cli.main(review) == 3
    assert read_table(run / "pairs_review/reviewed_pairs.tsv") == pairs
    for file in (structures / "metabolite_compound_map.tsv", source / "metabolites_registered.tsv"):
        original = file.read_bytes()
        file.write_bytes(original.replace(b"MET0001", b"MET9999"))
        assert cli.main([*args, "--out", str(tmp_path / "bad")]) == 2
        assert cli.main([*review, "--out", str(tmp_path / "bad")]) == 2
        assert not (tmp_path / "bad").exists()
        file.write_bytes(original)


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
    # timestamps differ when the second run crosses a second boundary; they belong to the
    # manifest and are not part of the deterministic output
    for key in ("overwritten", "started_at_utc", "finished_at_utc"):
        del first_manifest[key], second_manifest[key]
    assert first_manifest == second_manifest
