"""CLI wiring for ``rnp structures resolve`` and its offline ``--verify`` mode."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from resolve_support import (
    CAFFEIC,
    FIXED_NOW,
    GALLIC,
    FakeClock,
    FakePubChem,
    config_only,
    matched_row,
    run_resolve,
    stage,
)

from rnp import cli
from rnp.acquire.transport import NetworkError
from rnp.metabolites import resolve_stage
from rnp.structures.chem import ChemUnavailable


def fake_resolver(fake: FakePubChem):
    """A CLI-injectable run_structures_resolve bound to the in-memory fake."""
    original = resolve_stage.run_structures_resolve

    def wrapper(config, **kwargs):
        return original(
            config,
            fetcher=fake.fetcher,
            now=lambda: FIXED_NOW,
            clock=FakeClock(),
            sleep=lambda seconds: None,
            **kwargs,
        )

    return wrapper


def ambiguous_stage(tmp_path):
    """A stage whose single name-only identity hits two different structures."""
    left = {"cid": 101, "smiles": "CCO", "title": "mystery candidate A"}
    right = {"cid": 102, "smiles": "CCN", "title": "mystery candidate B"}
    records = []
    from resolve_support import record

    for entry in (left, right):
        records.append(record(entry["cid"], entry["smiles"], entry["title"]))
    fake = FakePubChem(records=records, names={"mystery metabolite": [101, 102]})
    config, metabolites_dir = stage(
        tmp_path, [matched_row("f001", "mystery metabolite", records[0])]
    )
    return fake, config, metabolites_dir


def test_help_names_the_pubchem_boundary_and_the_verify_mode(capsys):
    with pytest.raises(SystemExit) as exit_info:
        cli.main(["structures", "resolve", "--help"])
    assert exit_info.value.code == 0
    text = capsys.readouterr().out
    assert "pubchem.ncbi.nlm.nih.gov" in text
    assert "Exit codes:" in text
    assert "--metabolites" in text
    assert "--verify" in text


def test_command_is_listed_at_the_top_level(capsys):
    with pytest.raises(SystemExit) as exit_info:
        cli.main(["--help"])
    assert exit_info.value.code == 0
    assert "structures" in capsys.readouterr().out


def test_resolve_command_writes_the_stage_and_exits_zero(monkeypatch, tmp_path, capsys):
    fake = FakePubChem(records=[GALLIC, CAFFEIC], names={"caffeic acid": [CAFFEIC["cid"]]})
    config, metabolites_dir = stage(
        tmp_path,
        [
            matched_row("f001", "gallic acid", GALLIC, pubchem_cid="370"),
            matched_row("f002", "caffeic acid", CAFFEIC),
        ],
    )
    monkeypatch.setattr(cli, "run_structures_resolve", fake_resolver(fake))
    code = cli.main(
        [
            "structures",
            "resolve",
            "--config",
            str(config.path),
            "--metabolites",
            str(metabolites_dir),
            "--run-id",
            "r2",
        ]
    )
    assert code == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["stage_status"] == "complete"
    assert Path(payload["run_dir"]).is_dir()


def test_resolve_command_exits_three_when_review_is_needed(monkeypatch, tmp_path, capsys):
    fake, config, metabolites_dir = ambiguous_stage(tmp_path)
    monkeypatch.setattr(cli, "run_structures_resolve", fake_resolver(fake))
    code = cli.main(
        [
            "structures",
            "resolve",
            "--config",
            str(config.path),
            "--metabolites",
            str(metabolites_dir),
            "--run-id",
            "r2",
        ]
    )
    assert code == 3
    payload = json.loads(capsys.readouterr().out)
    assert payload["stage_status"] == "partial"
    assert payload["identities_needs_review"] == ["MET0001"]


def test_resolve_requires_config_and_metabolites(tmp_path, capsys):
    path = tmp_path / "run.yaml"
    path.write_text("placeholder: true\n", encoding="utf-8")
    assert cli.main(["structures", "resolve", "--config", str(path)]) == 2
    assert "--metabolites is required" in capsys.readouterr().err


def test_verify_and_config_are_mutually_exclusive(tmp_path, capsys):
    assert cli.main(["structures", "resolve", "--verify", str(tmp_path), "--config", "x"]) == 2
    assert "--verify cannot be combined" in capsys.readouterr().err


def test_resolve_rejects_a_non_stage_directory(tmp_path, capsys):
    row = matched_row("f001", "gallic acid", GALLIC, pubchem_cid="370")
    config = config_only(tmp_path, [row], block="")
    code = cli.main(
        ["structures", "resolve", "--config", str(config.path), "--metabolites", str(tmp_path)]
    )
    assert code == 2
    assert "not a metabolites stage directory" in capsys.readouterr().err


def test_verify_passes_on_a_clean_stage(tmp_path, capsys):
    fake, config, metabolites_dir = ambiguous_stage(tmp_path)
    summary, _ = run_resolve(config, metabolites_dir, fake)
    run_dir = Path(summary["run_dir"])
    assert cli.main(["structures", "resolve", "--verify", str(run_dir)]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["status"] == "verified"
    assert payload["problems"] == []


def test_verify_fails_on_a_tampered_stage(tmp_path, capsys):
    fake, config, metabolites_dir = ambiguous_stage(tmp_path)
    summary, _ = run_resolve(config, metabolites_dir, fake)
    run_dir = Path(summary["run_dir"])
    candidates = run_dir / "resolution_candidates.tsv"
    original = candidates.read_bytes()
    candidates.write_bytes(original + b"f001\tx\ty\n")
    try:
        assert cli.main(["structures", "resolve", "--verify", str(run_dir)]) == 1
        assert "no longer matches its audit" in capsys.readouterr().err
    finally:
        candidates.write_bytes(original)


def test_network_failure_exits_one_without_a_stage(monkeypatch, tmp_path, capsys):
    fake, config, metabolites_dir = ambiguous_stage(tmp_path)
    fake.error = NetworkError("offline")
    monkeypatch.setattr(cli, "run_structures_resolve", fake_resolver(fake))
    assert cli.main(
        [
            "structures",
            "resolve",
            "--config",
            str(config.path),
            "--metabolites",
            str(metabolites_dir),
            "--run-id",
            "r2",
        ]
    ) == 1
    assert "PubChem request failed" in capsys.readouterr().err
    assert not list(config.output_dir.glob("*_structures"))


def test_missing_rdkit_exits_two_before_any_request(monkeypatch, tmp_path, capsys):
    fake, config, metabolites_dir = ambiguous_stage(tmp_path)

    def raise_chem_unavailable():
        raise ChemUnavailable()

    monkeypatch.setattr(resolve_stage.chem, "toolkit_version", raise_chem_unavailable)
    assert cli.main(
        [
            "structures",
            "resolve",
            "--config",
            str(config.path),
            "--metabolites",
            str(metabolites_dir),
            "--run-id",
            "r2",
        ]
    ) == 2
    assert fake.requests == []
