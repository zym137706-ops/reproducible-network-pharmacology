"""M3.3.5 cross-check on molecule classes the seven samples never produce (Meeko, WSL).

The seven M3.3.2 samples cover only an aliphatic alcohol, fluorine, phenol, an alkene, an
aliphatic chain and a rigid ring. This module cross-checks the same fourteen synthetic molecule
classes as ``test_docking_rebuild_classes.py``: an oxime, pyridine, pyrrole, an amide, a thiol,
chloroethane, bromobenzene, a cation, phosphate, a nitro group, a sulfone, a carboxylic acid, a
guanidinium and an untyped macrocycle (whose PDBQT carries a ``REMARK Flexibility Score``).
Every molecule is prepared like a registered source of ``dock_pdbqt_samples.prepare_sample``,
written to PDBQT bytes and cross-checked from those bytes and the recorded preparation; the
class-specific evidence (aromatic atoms against AD4 type ``A``, charged atoms, the formal-charge
model sum) is asserted where the class exercises it. Nothing here claims that a ligand binds,
is active or was validated. The module-level importorskip keeps the whole file out of
environments without the optional ``dock`` extra (the Windows development environment); the
locked dock environment (official target, WSL) runs it.
"""

from __future__ import annotations

import pytest
from dock_ligand_support import ligand_protocol, registered_source, registry_row

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

from rnp.config import validate_document  # noqa: E402
from rnp.docking import (  # noqa: E402
    CHECK_NAMES,
    cross_check_ligand,
    cross_check_record_problems,
)
from rnp.docking.ligand import prepare_ligand  # noqa: E402
from rnp.docking.pdbqt import write_ligand_pdbqt  # noqa: E402

#: label, structure id, SMILES, untyped macrocycle setting: the same fourteen classes as
#: ``test_docking_rebuild_classes.CASES``. One unique STR id per molecule.
CASES: tuple[tuple[str, str, str, bool], ...] = (
    ("oxime", "STR9101", "C/C(C)=N/O", False),
    ("pyridine", "STR9102", "c1ccncc1", False),
    ("pyrrole", "STR9103", "c1cc[nH]c1", False),
    ("acetamide", "STR9104", "CC(N)=O", False),
    ("thiol", "STR9105", "CCS", False),
    ("chloroethane", "STR9106", "CCCl", False),
    ("bromobenzene", "STR9107", "c1ccc(Br)cc1", False),
    ("ethylammonium", "STR9108", "CC[NH3+]", False),
    ("phosphate", "STR9109", "OP(=O)(O)O", False),
    ("nitroethane", "STR9110", "CC[N+](=O)[O-]", False),
    ("sulfone", "STR9111", "CS(=O)(=O)C", False),
    ("butyric acid", "STR9112", "CCCC(=O)O", False),
    ("guanidinium", "STR9113", "NC(=[NH2+])N", False),
    ("untyped macrocycle", "STR9114", "C1CCCCCCCCCCC1", True),
)

#: Observed class-specific evidence in the locked environment (2026-12-28).
CLASS_EVIDENCE: dict[str, dict[str, object]] = {
    "pyridine": {
        "aromatic_atoms": 6,
        "aromatic_bonds": 6,
        "aromatic_carbons": 5,
        "net_charge": 0,
        "charged": [],
    },
    "pyrrole": {
        "aromatic_atoms": 5,
        "aromatic_bonds": 5,
        "aromatic_carbons": 4,
        "net_charge": 0,
        "charged": [],
    },
    "bromobenzene": {
        "aromatic_atoms": 6,
        "aromatic_bonds": 6,
        "aromatic_carbons": 6,
        "net_charge": 0,
        "charged": [],
    },
    "ethylammonium": {"net_charge": 1, "charged": [[2, 1]], "model_sum": 1.0},
    "guanidinium": {"net_charge": 1, "charged": [[2, 1]], "model_sum": 1.0},
    "nitroethane": {"net_charge": 0, "charged": [[2, 1], [4, -1]], "model_sum": 0.0},
    "phosphate": {"net_charge": 0, "charged": [], "model_sum": 0.0},
}


def cross_check_case(smiles: str, structure_id: str, untyped_macrocycles: bool):
    protocol = ligand_protocol()
    if untyped_macrocycles:
        protocol["preparation"]["meeko"].update({"untyped_macrocycles": True})
    preparation = prepare_ligand(
        protocol,
        registered_source(structure_id),
        embedding_seed=101,
        registry=[registry_row(smiles, structure_id)],
    )
    pdbqt = write_ligand_pdbqt(protocol, preparation)
    assert pdbqt.status == "written"
    result = cross_check_ligand(protocol, preparation, pdbqt)
    return protocol, preparation, pdbqt, result


@pytest.mark.parametrize(
    ("label", "structure_id", "smiles", "untyped_macrocycles"),
    CASES,
    ids=[case[0] for case in CASES],
)
def test_functional_group_cross_check_passes(
    label: str, structure_id: str, smiles: str, untyped_macrocycles: bool
):
    _protocol, _preparation, pdbqt, result = cross_check_case(
        smiles, structure_id, untyped_macrocycles
    )
    report = result.record
    validate_document(report, "dock_cross_check", "cross-check report")
    assert cross_check_record_problems(report) == []
    assert report["status"] == "passed"
    assert report["reason_codes"] == []
    assert report["notes"] == []
    assert report["rebuild"]["status"] == "rebuilt"
    assert report["files"]["ligand_pdbqt"]["sha256"] == pdbqt.sha256
    assert {name: report["checks"][name]["verdict"] for name in CHECK_NAMES} == {
        name: "passed" for name in CHECK_NAMES
    }
    assert report["coordinates"]["verdict"] == "passed"
    checks = report["checks"]
    aromatic = checks["aromaticity_match"]["evidence"]
    charges = checks["formal_charges_match"]["evidence"]
    stereo = checks["stereochemistry_match"]["evidence"]
    partial = checks["partial_charges_valid"]["evidence"]
    assert stereo["sdf"]["perceived_atoms_by_sdf_index"] == []
    assert stereo["sdf"]["perceived_bonds_by_sdf_index"] == []
    assert partial["model"]["deviations"] == []
    assert partial["model"]["max_abs_deviation"] <= partial["model"]["deviation_bound"]
    assert charges["source"]["net_charge"] == charges["sdf"]["net_charge"]
    assert (
        charges["source"]["charged_atoms_by_source_index"]
        == charges["sdf"]["charged_atoms_by_sdf_index"]
    )
    assert (
        charges["rebuilt"]["charged_atoms_by_sdf_index"]
        == charges["sdf"]["charged_atoms_by_sdf_index"]
    )
    assert partial["model"]["model_sum"] == float(charges["sdf"]["net_charge"])
    evidence = CLASS_EVIDENCE.get(label)
    if evidence is not None:
        if "aromatic_atoms" in evidence:
            assert aromatic["sdf"]["aromatic_atoms"] == evidence["aromatic_atoms"]
            assert aromatic["rebuilt"]["aromatic_atoms"] == evidence["aromatic_atoms"]
            assert aromatic["sdf"]["aromatic_bonds"] == evidence["aromatic_bonds"]
            assert (
                len(aromatic["ad4_aromatic_carbons"]["atoms_by_sdf_index"])
                == evidence["aromatic_carbons"]
            )
        assert charges["sdf"]["net_charge"] == evidence["net_charge"]
        assert charges["sdf"]["charged_atoms_by_sdf_index"] == evidence["charged"]
        assert charges["source"]["net_charge"] == evidence["net_charge"]
        assert charges["source"]["charged_atoms_by_source_index"] == evidence["charged"]
        if "model_sum" in evidence:
            assert partial["model"]["model_sum"] == evidence["model_sum"]
    if untyped_macrocycles:
        tree = result.rebuild.record["structure"]["torsion_tree"]
        assert tree["flexibility_score"] is not None
        assert result.rebuild.record["molecule"] is not None


def test_class_fixture_lists_every_class_and_every_id_once():
    assert [case[0] for case in CASES] == [
        "oxime",
        "pyridine",
        "pyrrole",
        "acetamide",
        "thiol",
        "chloroethane",
        "bromobenzene",
        "ethylammonium",
        "phosphate",
        "nitroethane",
        "sulfone",
        "butyric acid",
        "guanidinium",
        "untyped macrocycle",
    ]
    assert len({case[1] for case in CASES}) == 14
    assert set(CLASS_EVIDENCE) <= {case[0] for case in CASES}
