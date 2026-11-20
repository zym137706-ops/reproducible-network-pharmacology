"""`rnp metabolites import`: exit codes, the printed summary, --force, and the parser.

The command is offline (ADR-0005): everything here runs without the network.
"""

from __future__ import annotations

import json

import pytest
from metabolites_support import feature_row, import_command, write_config, write_features

from rnp.cli import main
from rnp.io.tables import read_table


def invoke(config, *extra, run_id="r1"):
    return main([*import_command(config, run_id), *extra])


# --- the happy path -------------------------------------------------------------------------------
def test_a_clean_table_prints_its_summary_and_exits_0(tmp_path, capsys):
    features = write_features(tmp_path, [feature_row("f001", "gallic acid")])
    assert invoke(write_config(tmp_path, features)) == 0
    printed = json.loads(capsys.readouterr().out)
    assert printed["status"] == "ok"
    assert printed["stage_status"] == "complete"
    assert printed["run_id"] == "r1_metabolites"
    assert printed["quarantine"] == []
    assert printed["summary"]["occurrences"] == 1
    assert (tmp_path / "results" / "r1_metabolites" / "metabolites_registered.tsv").is_file()


# --- exit codes ----------------------------------------------------------------------------------
def test_an_unusable_row_exits_2_and_writes_nothing(tmp_path, capsys):
    features = write_features(
        tmp_path,
        [feature_row("f001", "gallic acid"), feature_row("f001", "lactic acid")],
    )
    assert invoke(write_config(tmp_path, features)) == 2
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "unusable rows" in captured.err
    assert "f001" in captured.err
    assert not (tmp_path / "results").exists()


def test_a_conflicting_identity_exits_3(tmp_path, capsys):
    features = write_features(
        tmp_path,
        [
            feature_row("f001", "gallic acid"),
            feature_row("f002", "gallic acid", formula="C7H6O6"),
        ],
    )
    assert invoke(write_config(tmp_path, features)) == 3
    printed = json.loads(capsys.readouterr().out)
    assert printed["status"] == "partial"
    assert printed["stage_status"] == "partial"
    assert printed["identities_needs_review"] == ["MET0001"]
    assert printed["quarantine"] == ["f001", "f002"]


def test_a_missing_config_exits_2(tmp_path, capsys):
    assert main(["metabolites", "import", "--config", str(tmp_path / "nowhere.yaml")]) == 2
    assert "config not found" in capsys.readouterr().err


def test_an_existing_run_directory_needs_force(tmp_path, capsys):
    features = write_features(tmp_path, [feature_row("f001", "gallic acid")])
    config = write_config(tmp_path, features)
    assert invoke(config) == 0
    capsys.readouterr()
    assert invoke(config) == 2
    assert "already exists" in capsys.readouterr().err
    assert invoke(config, "--force") == 0
    printed = json.loads(capsys.readouterr().out)
    assert printed["status"] == "ok"
    manifest = json.loads(
        (tmp_path / "results" / "r1_metabolites" / "run_manifest.json").read_text(encoding="utf-8")
    )
    assert manifest["overwritten"] is True


def test_an_explicit_run_id_names_the_output_directory(tmp_path, capsys):
    features = write_features(tmp_path, [feature_row("f001", "gallic acid")])
    config = write_config(tmp_path, features)
    assert invoke(config, run_id="study1") == 0
    table = read_table(tmp_path / "results" / "study1_metabolites" / "metabolites_registered.tsv")
    assert [row["feature_id"] for row in table] == ["f001"]


# --- the parser ---------------------------------------------------------------------------------
def test_the_help_of_the_command_hides_the_run_id_and_names_the_options(capsys):
    with pytest.raises(SystemExit) as caught:
        main(["metabolites", "import", "--help"])
    assert caught.value.code == 0
    text = capsys.readouterr().out
    assert "--config" in text and "--force" in text
    assert "--run-id" not in text


def test_the_metabolites_group_lists_import(capsys):
    with pytest.raises(SystemExit) as caught:
        main(["metabolites", "--help"])
    assert caught.value.code == 0
    assert "import" in capsys.readouterr().out
