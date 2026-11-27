"""Unit tests for the structures resolve library (fake PubChem transport)."""

from __future__ import annotations

import hashlib
import json
from decimal import Decimal
from pathlib import Path

import pytest
from metabolites_support import feature_row
from resolve_support import (
    CAFFEIC,
    FIXED_NOW,
    GALLIC,
    FakeClock,
    FakePubChem,
    NoSleep,
    config_only,
    matched_row,
    record,
    run_resolve,
    stage,
)

from rnp.acquire.transport import NetworkError
from rnp.errors import ConfigError, InputError
from rnp.io.tables import read_table
from rnp.metabolites import mass
from rnp.metabolites.adducts import load_adducts, mz_from_neutral_mass
from rnp.metabolites.pubchem import LookupUnavailable, extended_path
from rnp.metabolites.resolve_stage import (
    resolve_options,
    run_structures_resolve,
    verify_resolution,
)


def table(run_dir: Path, name: str) -> list:
    return read_table(run_dir / name)


def audit(run_dir: Path) -> dict:
    return json.loads((run_dir / "resolution_audit.json").read_text(encoding="utf-8"))


def accepted_pair(tmp_path):
    """A stage with one explicit and one name-only identification, plus its fake."""
    fake = FakePubChem(records=[GALLIC, CAFFEIC], names={"caffeic acid": [CAFFEIC["cid"]]})
    rows = [
        matched_row("f001", "gallic acid", GALLIC, pubchem_cid="370"),
        matched_row("f002", "caffeic acid", CAFFEIC),
    ]
    config, metabolites_dir = stage(tmp_path, rows)
    return fake, config, metabolites_dir


def test_accepts_explicit_and_name_only_identifications(tmp_path):
    fake, config, metabolites_dir = accepted_pair(tmp_path)
    summary, sleep = run_resolve(config, metabolites_dir, fake)
    run_dir = Path(summary["run_dir"])

    assert summary["stage_status"] == "complete"
    assert summary["identities_needs_review"] == []
    assert len(fake.requests) == 3
    assert "/cid/370/property/" in fake.requests[0]
    assert "/name/caffeic%20acid/cids/" in fake.requests[1]
    assert f"/cid/{CAFFEIC['cid']}/property/" in fake.requests[2]
    assert sleep.waits == []

    candidates = table(run_dir, "resolution_candidates.tsv")
    assert len(candidates) == 2
    gallic = next(row for row in candidates if row["feature_id"] == "f001")
    assert gallic["metabolite_id"] == "MET0001"
    assert gallic["method"] == "pubchem_cid"
    assert gallic["candidate_rank"] == "1"
    assert gallic["candidate_status"] == "accepted"
    assert gallic["mass_status"] == "within_tolerance"
    assert gallic["smiles"] == GALLIC["smiles"]
    assert gallic["issue_codes"] == ""
    caffeic = next(row for row in candidates if row["feature_id"] == "f002")
    assert caffeic["method"] == "name_search"
    assert caffeic["candidate_status"] == "accepted"
    assert caffeic["pubchem_cid"] == str(CAFFEIC["cid"])

    stp = table(run_dir, "stp_input.tsv")
    assert [(row["metabolite_id"], row["name"]) for row in stp] == [
        ("MET0001", "gallic acid"),
        ("MET0002", "caffeic acid"),
    ]
    draft = table(run_dir, "compounds_draft.tsv")
    assert [row["name"] for row in draft] == ["gallic acid", "caffeic acid"]
    assert draft[0]["stp_file"] == ""
    assert draft[0]["submission_id"] == ""
    assert draft[0]["source"] == "PubChem"

    report = audit(run_dir)
    assert report["stage_status"] == "complete"
    assert report["summary"]["identities"] == 2
    assert report["summary"]["occurrences_accepted"] == 2
    assert report["summary"]["requests"] == 3
    assert report["summary"]["errors"] == 0
    assert report["summary"]["warnings"] == 0
    evidence = report["evidence"]
    assert evidence[0]["metabolite_id"] == "MET0001"
    assert evidence[0]["method"] == "pubchem_cid"
    assert evidence[0]["query"] == "370"
    assert evidence[0]["candidates"][0]["same_key_cids"] == [370]
    assert evidence[0]["retrieval_ids"] == ["R0001"]


def test_msi4_name_only_is_not_attempted(tmp_path):
    fake = FakePubChem(records=[GALLIC], names={})
    config, metabolites_dir = stage(
        tmp_path, [matched_row("f001", "gallic acid", GALLIC, msi_level="4")]
    )
    summary, _ = run_resolve(config, metabolites_dir, fake)
    run_dir = Path(summary["run_dir"])

    assert summary["stage_status"] == "complete"
    assert fake.requests == []
    report = audit(run_dir)
    assert report["summary"]["identities_msi4_not_attempted"] == 1
    assert report["summary"]["requests"] == 0
    assert report["summary"]["warnings"] == 1
    row = table(run_dir, "resolution_candidates.tsv")[0]
    assert row["candidate_status"] == "msi4_not_attempted"
    assert row["issue_codes"] == "msi4_not_attempted"
    assert row["smiles"] == ""
    assert table(run_dir, "stp_input.tsv") == []
    assert table(run_dir, "compounds_draft.tsv") == []


def test_msi4_with_explicit_cid_is_resolved_and_recorded(tmp_path):
    fake = FakePubChem(records=[GALLIC], names={})
    config, metabolites_dir = stage(
        tmp_path,
        [matched_row("f001", "gallic acid", GALLIC, msi_level="4", pubchem_cid="370")],
    )
    summary, _ = run_resolve(config, metabolites_dir, fake)
    run_dir = Path(summary["run_dir"])

    assert summary["stage_status"] == "complete"
    row = table(run_dir, "resolution_candidates.tsv")[0]
    assert row["candidate_status"] == "accepted"
    assert row["issue_codes"] == "msi4_identifier_supplied"
    report = audit(run_dir)
    assert report["summary"]["identities_accepted"] == 1
    assert report["summary"]["identities_msi4_not_attempted"] == 0
    assert report["summary"]["warnings"] == 1
    assert [row["metabolite_id"] for row in table(run_dir, "stp_input.tsv")] == ["MET0001"]


def test_ambiguous_name_lists_every_candidate_and_parks_the_identity(tmp_path):
    left = record(101, "CCO", "mystery candidate A")
    right = record(102, "CCN", "mystery candidate B")
    fake = FakePubChem(records=[left, right], names={"mystery metabolite": [101, 102]})
    config, metabolites_dir = stage(tmp_path, [matched_row("f001", "mystery metabolite", left)])
    summary, _ = run_resolve(config, metabolites_dir, fake)
    run_dir = Path(summary["run_dir"])

    assert summary["stage_status"] == "partial"
    assert summary["identities_needs_review"] == ["MET0001"]
    candidates = table(run_dir, "resolution_candidates.tsv")
    assert [(row["candidate_rank"], row["pubchem_cid"]) for row in candidates] == [
        ("1", "101"),
        ("2", "102"),
    ]
    assert all(row["candidate_status"] == "ambiguous_structure" for row in candidates)
    assert candidates[0]["smiles"] == "CCO"
    assert candidates[1]["smiles"] == "CCN"
    assert candidates[0]["issue_codes"] == "ambiguous_structure"
    assert "ambiguous_structure" in candidates[1]["issue_codes"]
    report = audit(run_dir)
    assert report["summary"]["ambiguous_structures"] == 1
    assert report["summary"]["errors"] == 1
    assert table(run_dir, "stp_input.tsv") == []
    assert table(run_dir, "compounds_draft.tsv") == []


def test_unknown_name_is_reported_without_structure(tmp_path):
    fake = FakePubChem(records=[GALLIC], names={})
    config, metabolites_dir = stage(tmp_path, [matched_row("f001", "vanillic acid", GALLIC)])
    summary, _ = run_resolve(config, metabolites_dir, fake)
    run_dir = Path(summary["run_dir"])

    assert summary["stage_status"] == "partial"
    assert len(fake.requests) == 1
    assert "/name/vanillic%20acid/cids/" in fake.requests[0]
    row = table(run_dir, "resolution_candidates.tsv")[0]
    assert row["candidate_status"] == "name_not_found"
    assert row["candidate_rank"] == ""
    assert row["smiles"] == ""
    assert row["mass_status"] == "not_evaluated"
    assert row["issue_codes"] == "name_not_found"
    report = audit(run_dir)
    assert report["summary"]["errors"] == 1
    assert summary["identities_needs_review"] == ["MET0001"]


def test_unknown_inchikey_is_reported_as_explicit_identifier_not_found(tmp_path):
    fake = FakePubChem(records=[GALLIC], names={})
    config, metabolites_dir = stage(
        tmp_path,
        [matched_row("f001", "gallic acid", GALLIC, inchikey="AAAAAAAAAAAAAA-UHFFFAOYSA-N")],
    )
    summary, _ = run_resolve(config, metabolites_dir, fake)
    run_dir = Path(summary["run_dir"])

    assert summary["stage_status"] == "partial"
    assert all("/name/" not in url for url in fake.requests)
    assert len(fake.requests) == 1
    row = table(run_dir, "resolution_candidates.tsv")[0]
    assert row["candidate_status"] == "explicit_identifier_not_found"
    assert row["issue_codes"] == "explicit_identifier_not_found"
    assert row["inchikey"] == "AAAAAAAAAAAAAA-UHFFFAOYSA-N"


def test_disagreeing_identifiers_are_a_conflict(tmp_path):
    fake = FakePubChem(records=[GALLIC, CAFFEIC], names={})
    config, metabolites_dir = stage(
        tmp_path,
        [
            matched_row(
                "f001", "gallic acid", GALLIC, pubchem_cid="370", inchikey=CAFFEIC["inchikey"]
            )
        ],
    )
    summary, _ = run_resolve(config, metabolites_dir, fake)
    run_dir = Path(summary["run_dir"])

    assert summary["stage_status"] == "partial"
    assert len(fake.requests) == 1
    row = table(run_dir, "resolution_candidates.tsv")[0]
    assert row["candidate_status"] == "identifier_conflict"
    assert row["issue_codes"] == "identifier_conflict"


def test_formula_conflict_with_the_pubchem_record(tmp_path):
    fake = FakePubChem(records=[GALLIC], names={})
    config, metabolites_dir = stage(
        tmp_path,
        [matched_row("f001", "gallic acid", GALLIC, pubchem_cid="370", formula="C6H6O4")],
    )
    summary, _ = run_resolve(config, metabolites_dir, fake)
    run_dir = Path(summary["run_dir"])

    assert summary["stage_status"] == "partial"
    row = table(run_dir, "resolution_candidates.tsv")[0]
    assert row["candidate_status"] == "identifier_conflict"
    assert "identifier_conflict" in row["issue_codes"]
    report = audit(run_dir)
    assert report["summary"]["errors"] >= 1


def test_mass_mismatch_blocks_an_explicit_identifier(tmp_path):
    fake = FakePubChem(records=[GALLIC], names={})
    theoretical = mz_from_neutral_mass(GALLIC["mono"], load_adducts().get("[M-H]-"))
    observed = mass.mass_text(theoretical * Decimal("1.00003"))
    config, metabolites_dir = stage(
        tmp_path,
        [matched_row("f001", "gallic acid", GALLIC, pubchem_cid="370", mz=observed)],
    )
    summary, _ = run_resolve(config, metabolites_dir, fake)
    run_dir = Path(summary["run_dir"])

    assert summary["stage_status"] == "partial"
    row = table(run_dir, "resolution_candidates.tsv")[0]
    assert row["candidate_status"] == "needs_review"
    assert row["mass_status"] == "mass_mismatch"
    assert row["ppm"] == "30.00"
    assert "mass_mismatch" in row["issue_codes"]
    report = audit(run_dir)
    assert report["summary"]["mass_mismatches"] == 1
    assert report["summary"]["errors"] == 2
    assert summary["identities_needs_review"] == ["MET0001"]


def test_name_only_is_not_accepted_when_a_mass_is_not_evaluable(tmp_path):
    fake = FakePubChem(records=[CAFFEIC], names={"caffeic acid": [CAFFEIC["cid"]]})
    unevaluable = feature_row(
        "f002",
        "caffeic acid",
        formula=CAFFEIC["formula"],
        mz="",
        adduct="",
        charge="",
        ion_mode="",
        neutral_mass="",
    )
    config, metabolites_dir = stage(
        tmp_path, [matched_row("f001", "caffeic acid", CAFFEIC), unevaluable]
    )
    summary, _ = run_resolve(config, metabolites_dir, fake)
    run_dir = Path(summary["run_dir"])

    assert summary["stage_status"] == "partial"
    assert summary["identities_needs_review"] == ["MET0001"]
    candidates = table(run_dir, "resolution_candidates.tsv")
    assert len(candidates) == 2
    by_feature = {row["feature_id"]: row for row in candidates}
    assert by_feature["f001"]["mass_status"] == "within_tolerance"
    assert by_feature["f001"]["issue_codes"] == ""
    assert by_feature["f002"]["mass_status"] == "mass_not_evaluable"
    assert by_feature["f002"]["issue_codes"] == "mass_not_evaluable"
    report = audit(run_dir)
    assert report["summary"]["mass_not_evaluable"] == 1
    assert report["summary"]["errors"] == 1
    assert report["summary"]["warnings"] == 1
    assert table(run_dir, "stp_input.tsv") == []


def test_name_only_with_neutral_mass_only_is_accepted(tmp_path):
    fake = FakePubChem(records=[CAFFEIC], names={"caffeic acid": [CAFFEIC["cid"]]})
    row = feature_row(
        "f001",
        "caffeic acid",
        formula=CAFFEIC["formula"],
        neutral_mass=CAFFEIC["mono"],
        mz="",
        adduct="",
        charge="",
        ion_mode="",
    )
    config, metabolites_dir = stage(tmp_path, [row])
    summary, _ = run_resolve(config, metabolites_dir, fake)
    run_dir = Path(summary["run_dir"])

    assert summary["stage_status"] == "complete"
    candidate = table(run_dir, "resolution_candidates.tsv")[0]
    assert candidate["candidate_status"] == "accepted"
    assert candidate["mass_status"] == "within_tolerance"
    assert candidate["observed_mz"] == ""
    assert candidate["adduct"] == ""
    assert candidate["charge"] == ""
    assert candidate["ppm"] == "0.00"


def test_explicit_identity_with_unknown_adduct_is_accepted(tmp_path):
    fake = FakePubChem(records=[GALLIC], names={})
    row = feature_row(
        "f001",
        "gallic acid",
        pubchem_cid="370",
        formula="C7H6O5",
        mz="150.000",
        adduct="[M+K]+",
        charge="-1",
        ion_mode="negative",
    )
    config, metabolites_dir = stage(tmp_path, [row])
    summary, _ = run_resolve(config, metabolites_dir, fake)
    run_dir = Path(summary["run_dir"])

    assert summary["stage_status"] == "complete"
    candidate = table(run_dir, "resolution_candidates.tsv")[0]
    assert candidate["candidate_status"] == "accepted"
    assert candidate["mass_status"] == "mass_not_evaluable"
    assert candidate["issue_codes"] == "mass_not_evaluable"
    report = audit(run_dir)
    assert report["summary"]["mass_not_evaluable"] == 1
    assert report["summary"]["warnings"] == 1
    assert report["summary"]["identities_accepted"] == 1
    assert [row["name"] for row in table(run_dir, "stp_input.tsv")] == ["gallic acid"]


def test_import_conflict_is_carried_over_without_requests(tmp_path):
    fake = FakePubChem(records=[GALLIC], names={})
    rows = [
        feature_row("f001", "vanillic acid", formula="C8H8O4"),
        feature_row("f002", "vanillic acid", formula="C7H6O5"),
    ]
    config, metabolites_dir = stage(tmp_path, rows)
    summary, _ = run_resolve(config, metabolites_dir, fake)
    run_dir = Path(summary["run_dir"])

    assert summary["stage_status"] == "partial"
    assert fake.requests == []
    candidates = table(run_dir, "resolution_candidates.tsv")
    assert all(row["candidate_status"] == "needs_review" for row in candidates)
    assert all("identity_conflict" in row["issue_codes"] for row in candidates)
    report = audit(run_dir)
    assert report["summary"]["errors"] >= 1


def test_rerun_reproduces_the_tables_and_audit_byte_for_byte(tmp_path):
    fake, config, metabolites_dir = accepted_pair(tmp_path)
    first, _ = run_resolve(config, metabolites_dir, fake, run_id="r2")
    second, _ = run_resolve(config, metabolites_dir, fake, run_id="r2", force=True)
    dir1 = Path(first["run_dir"])
    dir2 = Path(second["run_dir"])
    for name in (
        "resolution_candidates.tsv",
        "stp_input.tsv",
        "compounds_draft.tsv",
        "resolution_audit.json",
    ):
        assert (dir1 / name).read_bytes() == (dir2 / name).read_bytes(), name


def test_every_response_is_frozen_under_the_cache_directory(tmp_path):
    fake, config, metabolites_dir = accepted_pair(tmp_path)
    summary, _ = run_resolve(config, metabolites_dir, fake)
    report = audit(Path(summary["run_dir"]))
    cache_dir = Path(report["lookup"]["cache_dir"])
    assert report["retrievals"][0]["retrieval_id"] == "R0001"
    assert report["retrievals"][0]["cache_file"].startswith("cid_property/")
    for entry in report["retrievals"]:
        target = cache_dir / entry["cache_file"]
        assert extended_path(target).is_file(), entry["cache_file"]
        body = extended_path(target).read_bytes()
        assert len(body) == entry["size"]
        assert hashlib.sha256(body).hexdigest() == entry["sha256"]
        json.loads(body)


def test_verify_resolution_passes_on_a_fresh_stage(tmp_path):
    fake, config, metabolites_dir = accepted_pair(tmp_path)
    summary, _ = run_resolve(config, metabolites_dir, fake)
    assert verify_resolution(Path(summary["run_dir"])) == []


def test_verify_resolution_reports_a_tampered_table(tmp_path):
    fake, config, metabolites_dir = accepted_pair(tmp_path)
    summary, _ = run_resolve(config, metabolites_dir, fake)
    candidates = Path(summary["run_dir"]) / "resolution_candidates.tsv"
    original = candidates.read_bytes()
    candidates.write_bytes(original + b"f001\tx\ty\n")
    try:
        problems = verify_resolution(Path(summary["run_dir"]))
        assert any("resolution_candidates" in problem for problem in problems)
    finally:
        candidates.write_bytes(original)


def test_verify_resolution_reports_a_tampered_cache_file(tmp_path):
    fake, config, metabolites_dir = accepted_pair(tmp_path)
    summary, _ = run_resolve(config, metabolites_dir, fake)
    report = audit(Path(summary["run_dir"]))
    entry = report["retrievals"][0]
    target = Path(report["lookup"]["cache_dir"]) / entry["cache_file"]
    original = extended_path(target).read_bytes()
    extended_path(target).write_bytes(b"{}")
    try:
        problems = verify_resolution(Path(summary["run_dir"]))
        assert any(entry["retrieval_id"] in problem for problem in problems)
    finally:
        extended_path(target).write_bytes(original)


def test_verify_resolution_reports_a_missing_cache_file(tmp_path):
    fake, config, metabolites_dir = accepted_pair(tmp_path)
    summary, _ = run_resolve(config, metabolites_dir, fake)
    report = audit(Path(summary["run_dir"]))
    entry = report["retrievals"][0]
    target = Path(report["lookup"]["cache_dir"]) / entry["cache_file"]
    extended_path(target).unlink()
    problems = verify_resolution(Path(summary["run_dir"]))
    assert any("missing" in problem for problem in problems)


def test_verify_rejects_a_directory_without_an_audit(tmp_path):
    with pytest.raises(InputError, match="not a structures stage directory"):
        verify_resolution(tmp_path / "nowhere")


def test_tampered_metabolites_stage_is_rejected(tmp_path):
    fake = FakePubChem(records=[GALLIC], names={})
    config, metabolites_dir = stage(
        tmp_path, [matched_row("f001", "gallic acid", GALLIC, pubchem_cid="370")]
    )
    registered = metabolites_dir / "metabolites_registered.tsv"
    original = registered.read_bytes()
    registered.write_bytes(original.replace(b"f001", b"fX01"))
    try:
        with pytest.raises(InputError, match="inconsistent with its own audit"):
            run_resolve(config, metabolites_dir, fake)
    finally:
        registered.write_bytes(original)


def test_network_failure_stops_the_run_before_any_output(tmp_path):
    fake, config, metabolites_dir = accepted_pair(tmp_path)
    fake.error = NetworkError("offline")
    with pytest.raises(LookupUnavailable, match="PubChem request failed"):
        run_resolve(config, metabolites_dir, fake)
    assert not any(path.name.endswith("_structures") for path in config.output_dir.iterdir())


def test_resolve_options_defaults_and_overrides(tmp_path):
    row = matched_row("f001", "gallic acid", GALLIC, pubchem_cid="370")
    options = resolve_options(config_only(tmp_path, [row], block=""))
    assert options.tolerance_ppm == 10
    assert options.cache_dir == (tmp_path / "data" / "cache" / "pubchem").resolve()

    config = config_only(
        tmp_path,
        [row],
        block="resolve:\n  tolerance_ppm: 25\n  cache_dir: cache/pubchem\n",
    )
    options = resolve_options(config)
    assert options.tolerance_ppm == 25
    assert options.cache_dir == (tmp_path / "cache" / "pubchem").resolve()


def test_tolerance_must_be_positive(tmp_path):
    row = matched_row("f001", "gallic acid", GALLIC, pubchem_cid="370")
    with pytest.raises(ConfigError) as excinfo:
        config_only(tmp_path, [row], block="resolve:\n  tolerance_ppm: 0\n")
    assert any("tolerance_ppm" in line for line in excinfo.value.details)


def test_throttle_sleeps_between_requests(tmp_path):
    fake = FakePubChem(records=[GALLIC, CAFFEIC], names={"caffeic acid": [CAFFEIC["cid"]]})
    rows = [
        matched_row("f001", "gallic acid", GALLIC, pubchem_cid="370"),
        matched_row("f002", "caffeic acid", CAFFEIC),
    ]
    config, metabolites_dir = stage(tmp_path, rows)
    sleep = NoSleep()
    run_structures_resolve(
        config,
        metabolites_dir=metabolites_dir,
        run_id="r1",
        fetcher=fake.fetcher,
        now=lambda: FIXED_NOW,
        clock=FakeClock(tick=0.05),
        sleep=sleep,
    )
    assert sleep.waits == pytest.approx([0.15, 0.15])
