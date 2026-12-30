"""M3.3.2 sample replay: the seven synthetic fixtures against their observed hashes.

Replays the seven M3.3.2 samples (see ``dock_pdbqt_samples``) through
``write_ligand_pdbqt`` and asserts the exact observed constants recorded as literals in
that module: the full PDBQT SHA-256, the torsion count and the atom counts. The hashes
are regression constants of the locked dock environment, not a scientific value: nothing
here claims that a written PDBQT binds, is active or was validated. The module-level
importorskip keeps the whole file out of environments without the optional ``dock``
extra (the Windows development environment); the locked dock environment (official
target, WSL) runs it.
"""

from __future__ import annotations

import re
from dataclasses import fields

import pytest
from dock_pdbqt_samples import (
    FROZEN_CONTROL,
    REGISTERED,
    SAMPLES,
    PdbqtSample,
    prepare_sample,
    render_table,
    sample_protocol,
)

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

from rnp.docking.pdbqt import LigandPdbqt, write_ligand_pdbqt  # noqa: E402


@pytest.mark.parametrize("sample", SAMPLES, ids=[sample.label for sample in SAMPLES])
def test_sample_replays_to_the_observed_constants(sample: PdbqtSample):
    result = write_ligand_pdbqt(sample_protocol(sample), prepare_sample(sample), repeat=2)

    assert isinstance(result, LigandPdbqt)
    assert result.status == "written", result.notes
    assert result.reason_codes == ()
    assert result.notes == ()
    assert result.sha256 == sample.expected_sha256
    assert result.torsdof == sample.expected_torsdof
    counts = result.atom_counts
    assert counts["pdbqt_atoms"] == sample.expected_pdbqt_atoms
    assert counts["sdf_atoms"] == sample.expected_sdf_atoms
    assert counts["pdbqt_polar_hydrogens"] == sample.expected_polar_hydrogens
    assert counts["pdbqt_nonpolar_hydrogens"] == sample.expected_nonpolar_hydrogens
    assert counts["pdbqt_heavy_atoms"] == counts["sdf_heavy_atoms"]
    remarks = result.remarks
    assert len(remarks["index_map"]) == counts["pdbqt_atoms"]
    assert len(remarks["smiles_idx"]) + len(remarks["h_parent"]) == counts["pdbqt_atoms"]


def test_module_holds_exactly_seven_samples_with_distinct_hashes():
    assert len(SAMPLES) == 7
    hashes = [sample.expected_sha256 for sample in SAMPLES]
    assert len(set(hashes)) == 7


def test_sample_table_is_complete():
    assert {field.name for field in fields(PdbqtSample)} == {
        "label",
        "kind",
        "smiles",
        "structure_id",
        "embedding_seed",
        "ligand_changes",
        "meeko_changes",
        "expected_sha256",
        "expected_torsdof",
        "expected_pdbqt_atoms",
        "expected_sdf_atoms",
        "expected_polar_hydrogens",
        "expected_nonpolar_hydrogens",
    }
    for sample in SAMPLES:
        assert sample.label
        assert sample.kind in (REGISTERED, FROZEN_CONTROL)
        assert sample.structure_id
        assert isinstance(sample.embedding_seed, int) and not isinstance(
            sample.embedding_seed, bool
        )
        assert isinstance(sample.ligand_changes, dict)
        assert isinstance(sample.meeko_changes, dict)
        assert (sample.smiles is None) == (sample.kind == FROZEN_CONTROL)
        assert re.fullmatch(r"[0-9a-f]{64}", sample.expected_sha256)
        assert sample.expected_sha256 != "0" * 64
        assert sample.expected_torsdof >= 0
        for count in (
            sample.expected_pdbqt_atoms,
            sample.expected_sdf_atoms,
            sample.expected_polar_hydrogens,
            sample.expected_nonpolar_hydrogens,
        ):
            assert count >= 0


def test_render_table_is_deterministic_and_carries_the_expected_prefix():
    rows = render_table()
    assert rows == render_table()
    assert len(rows) == len(SAMPLES) + 1
    assert rows[0].startswith("| label |")
    ethanol = SAMPLES[0]
    row = rows[1]
    assert row.startswith("| ethanol |")
    assert ethanol.expected_sha256[:16] in row
