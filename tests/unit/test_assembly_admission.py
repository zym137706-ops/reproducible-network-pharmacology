"""Real G10 admission entry passed through frozen-assembly enumeration."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import pytest
from dock_assembly_support import BASE, frozen_directory
from dock_linked_fixture import full_assembly_protocol, synthetic_protocol
from test_docking_admission import _completed_review

from rnp.docking import inspect_g10
from rnp.docking.assembly import enumerate_admitted_assembly
from rnp.errors import InputError


def _first_chain(check_dir: Path) -> dict[str, str]:
    line = (check_dir / "receptor_records.jsonl").read_text(encoding="utf-8").splitlines()[0]
    return json.loads(line)["chain"]


@pytest.fixture
def admitted(tmp_path, monkeypatch):
    _, check_dir, out, config, _, _ = _completed_review(tmp_path, monkeypatch)
    admission = inspect_g10(config, out)
    assert len(admission.admitted) == 1
    entry = admission.admitted[0]
    return admission, entry, _first_chain(check_dir)


def test_admitted_entry_enumerates_one_declared_receptor_chain(
    tmp_path, admitted
):
    admission, entry, chain = admitted
    directory = frozen_directory(
        tmp_path,
        replace(BASE, pdb_id=entry["pdb_id"], assembly_id=entry["assembly_id"]),
        accession=entry["target_uniprot"],
        name="assembly_acquisition",
    )
    result = enumerate_admitted_assembly(
        directory,
        admission,
        pair_id=entry["pair_id"],
        receptor_id=entry["receptor_id"],
        protocol=synthetic_protocol(),
        declared_chains=[
            {
                "entity_id": chain["entity_id"],
                "label_asym_id": chain["label_asym_id"],
                "auth_asym_id": chain["auth_asym_id"],
            }
        ],
    )
    assert result.status == "enumerated"
    assert result.problems == ()
    assert result.record["pdb_id"] == entry["pdb_id"]
    assert result.record["accession"] == entry["target_uniprot"]
    assert result.record["assembly_id"] == entry["assembly_id"]
    assert result.retained_chains == (
        {
            "entity_id": chain["entity_id"],
            "label_asym_id": chain["label_asym_id"],
            "auth_asym_id": chain["auth_asym_id"],
        },
    )


def test_admitted_entry_enumerates_the_full_synthetic_assembly(
    tmp_path, admitted
):
    admission, entry, _ = admitted
    directory = frozen_directory(
        tmp_path,
        replace(BASE, pdb_id=entry["pdb_id"], assembly_id=entry["assembly_id"]),
        accession=entry["target_uniprot"],
        name="full",
    )
    result = enumerate_admitted_assembly(
        directory,
        admission,
        pair_id=entry["pair_id"],
        receptor_id=entry["receptor_id"],
        protocol=full_assembly_protocol(),
    )
    assert result.status == "enumerated"
    assert result.record["protein_chains"] == [
        {"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A"},
        {"entity_id": "1", "label_asym_id": "B", "auth_asym_id": "B"},
    ]


def test_unknown_g10_pair_is_rejected(tmp_path, admitted):
    admission, entry, chain = admitted
    directory = frozen_directory(
        tmp_path,
        replace(BASE, pdb_id=entry["pdb_id"], assembly_id=entry["assembly_id"]),
        accession=entry["target_uniprot"],
        name="assembly",
    )
    declared = [
        {
            "entity_id": chain["entity_id"],
            "label_asym_id": chain["label_asym_id"],
            "auth_asym_id": chain["auth_asym_id"],
        }
    ]
    with pytest.raises(InputError, match="unknown G10 receptor combination"):
        enumerate_admitted_assembly(
            directory,
            admission,
            pair_id="PAIR-ffffffffffff",
            receptor_id=entry["receptor_id"],
            protocol=synthetic_protocol(),
            declared_chains=declared,
        )


def test_drifted_admitted_assembly_id_is_blocked(tmp_path, admitted):
    admission, entry, _ = admitted
    directory = frozen_directory(
        tmp_path,
        replace(BASE, pdb_id=entry["pdb_id"], assembly_id="not-recorded"),
        accession=entry["target_uniprot"],
        name="drifted",
    )
    result = enumerate_admitted_assembly(
        directory,
        admission,
        pair_id=entry["pair_id"],
        receptor_id=entry["receptor_id"],
        protocol=full_assembly_protocol(),
    )
    assert result.status == "blocked"
    assert "assembly_drift" in result.record["reason_codes"]


def test_non_admission_object_is_rejected(tmp_path, admitted):
    _, entry, _ = admitted
    directory = frozen_directory(
        tmp_path,
        replace(BASE, pdb_id=entry["pdb_id"], assembly_id=entry["assembly_id"]),
        accession=entry["target_uniprot"],
        name="not-admission",
    )
    with pytest.raises(InputError, match="G10Admission"):
        enumerate_admitted_assembly(
            directory,
            object(),
            pair_id=entry["pair_id"],
            receptor_id=entry["receptor_id"],
            protocol=full_assembly_protocol(),
        )
