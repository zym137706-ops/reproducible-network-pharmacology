"""M3.3.4 joint acceptance: rebuild every observed PDBQT cell of the mapping grid.

Replays the 28 cells of ``dock_mapping_acceptance`` (seven synthetic samples times four
allowed ``merge_these_atom_types`` settings) through ``rebuild_ligand_from_pdbqt`` and
asserts that every written PDBQT rebuilds on its own bytes: status ``rebuilt`` with an
empty problem list, the AD4 types and TORSDOF of the writer-side facts, the hydrogen
bookkeeping of the writer-side atom counts, and the SHA-256 binding. The comparison with
the prepared SDF belongs to the later cross-check slice (M3.3.5) and is deliberately not
made here: this module only verifies that the PDBQT bytes alone are sufficient evidence.
The literals are regression constants of the locked dock environment, not a scientific
value: nothing here claims that a rebuilt ligand binds, is active or was validated. The
module-level importorskip keeps the whole file out of environments without the optional
``dock`` extra (the Windows development environment); the locked dock environment
(official target, WSL) runs it.
"""

from __future__ import annotations

import pytest
from dock_mapping_acceptance import MERGE_SETTINGS, build_cell_parts
from dock_pdbqt_samples import SAMPLES, PdbqtSample

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

from rnp.docking.rebuild import (  # noqa: E402
    STATUS_REBUILT,
    rebuild_ligand_from_pdbqt,
    rebuild_record_problems,
)
from rnp.structures import chem  # noqa: E402


def _merge_text(merge: tuple[str, ...]) -> str:
    return "+".join(merge) if merge else "none"


@pytest.mark.parametrize("sample", SAMPLES, ids=lambda sample: sample.label)
@pytest.mark.parametrize("merge", MERGE_SETTINGS, ids=_merge_text)
def test_cell_rebuilds_from_its_own_bytes(sample: PdbqtSample, merge: tuple[str, ...]):
    _protocol, _preparation, pdbqt, _mapping = build_cell_parts(sample, merge)
    rebuilt = rebuild_ligand_from_pdbqt(pdbqt.pdbqt)
    assert rebuilt.status == STATUS_REBUILT
    assert rebuilt.reason_codes == ()
    assert rebuilt.notes == ()
    assert rebuild_record_problems(rebuilt.record) == []
    structure = rebuilt.record["structure"]
    assert sorted({row["ad4_atom_type"] for row in structure["atoms"]}) == list(
        pdbqt.atom_types
    )
    assert structure["torsion_tree"]["torsdof"] == pdbqt.torsdof
    # Branches are listed in BRANCH-line order, each with the atoms of its rigid body.
    branch_lines = [
        (int(tokens[0]) - 1, int(tokens[1]) - 1)
        for tokens in (
            line.split()[1:3]
            for line in pdbqt.pdbqt.decode("ascii").split("\n")
            if line.startswith("BRANCH ")
        )
    ]
    recorded = structure["torsion_tree"]["branches"]
    assert [(branch["parent"], branch["first"]) for branch in recorded] == branch_lines
    assert all(branch["first"] == branch["atoms"][0] for branch in recorded)
    molecule = rebuilt.record["molecule"]
    assert chem.component_count(rebuilt.molecule) == 1
    counts = pdbqt.atom_counts
    assert molecule["hydrogen_atoms"] == (
        counts["pdbqt_atoms"] - counts["pdbqt_heavy_atoms"]
    )
    assert molecule["retained_polar_hydrogens"] == counts["pdbqt_polar_hydrogens"]
    assert molecule["retained_nonpolar_hydrogens"] == counts["pdbqt_nonpolar_hydrogens"]
    assert molecule["merged_hydrogens"] == counts["merged_hydrogens"]
    assert rebuilt.record["pdbqt_sha256"] == pdbqt.sha256
    assert rebuilt.sha256 == pdbqt.sha256
    assert rebuilt.molecule is not None
    assert rebuilt.molecule.GetNumConformers() == 1
