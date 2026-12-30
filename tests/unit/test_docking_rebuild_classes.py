"""M3.3.4 rebuild molecule classes the seven samples never produce.

The seven M3.3.2 samples cover only an aliphatic alcohol, fluorine, phenol, an alkene, an
aliphatic chain and a rigid ring. This module extends the rebuild coverage to functional
groups and charges they never produce: an oxime, pyridine, pyrrole, an amide, a thiol,
chloroethane, bromobenzene, a cation, phosphate, a nitro group, a sulfone, a carboxylic
acid, a guanidinium and an untyped macrocycle (with ``untyped_macrocycles: True``, so the
PDBQT text carries a ``REMARK Flexibility Score`` line). Every molecule is synthetic and
prepared exactly like a registered source of ``dock_pdbqt_samples.prepare_sample``, written
to PDBQT bytes and rebuilt from those bytes alone.

The prepared SDF is a TEST ORACLE here and nothing else: the molecule read back from
``preparation.files["ligand_sdf"]`` is compared with the rebuild output (element, formal
charge, hydrogen bookkeeping, bonds, canonical SMILES, coordinates) but is never an input
to ``rebuild_ligand_from_pdbqt``. This file does NOT implement the seven cross-checks of
M3.3.5; it only widens the rebuild evidence beyond the seven sample structures. Nothing
here claims that a rebuilt ligand binds, is active or was validated. The module-level
importorskip keeps the whole file out of environments without the optional ``dock`` extra
(the Windows development environment); the locked dock environment (official target, WSL)
runs it.
"""

from __future__ import annotations

from typing import Any

import pytest
from dock_ligand_support import ligand_protocol, registered_source, registry_row

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

from rnp.docking.ligand import prepare_ligand  # noqa: E402
from rnp.docking.pdbqt import LigandPdbqt, write_ligand_pdbqt  # noqa: E402
from rnp.docking.rebuild import (  # noqa: E402
    STATUS_REBUILT,
    LigandRebuild,
    rebuild_ligand_from_pdbqt,
    rebuild_record_problems,
)
from rnp.structures import chem  # noqa: E402

#: label, structure id, SMILES, untyped macrocycle setting. One unique STR id per molecule.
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
    ("untyped macrocycle", "STR9114", "C1CCCCCCCCC1", True),
)

#: Coordinate agreement of a PDBQT ATOM column with the oracle SDF atom, per axis, in
#: angstrom (the PDBQT columns carry three decimals, the SD file four, so two writings of
#: the same coordinate differ by at most half a thousandth). The ``+FLOAT_NOISE`` slack
#: only absorbs binary float representation noise at that exact boundary (0.0005 appears
#: in IEEE-754 arithmetic as ``0.0005000000000000004``); it does not widen the geometric
#: tolerance.
COORDINATE_TOLERANCE = 0.0005
FLOAT_NOISE = 1e-9


def rebuild_case(
    smiles: str, structure_id: str, untyped_macrocycles: bool
) -> tuple[dict[str, Any], LigandPdbqt, LigandRebuild]:
    """Prepare, write and rebuild one synthetic molecule; nothing is written to disk.

    The preparation follows ``dock_pdbqt_samples.prepare_sample`` for a registered source
    under the default protocol, with ``untyped_macrocycles`` applied to the Meeko settings
    where requested.
    """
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
    if pdbqt.status != "written":
        raise AssertionError(f"{structure_id} {smiles}: PDBQT blocked: {pdbqt.notes}")
    return preparation, pdbqt, rebuild_ligand_from_pdbqt(pdbqt.pdbqt)


def bond_type_of(bond: Any) -> str:
    """The record's bond-type vocabulary for one RDKit bond."""
    if bond.GetIsAromatic() or str(bond.GetBondType()) == "AROMATIC":
        return "aromatic"
    return str(bond.GetBondType()).lower()


@pytest.mark.parametrize(
    ("label", "structure_id", "smiles", "untyped_macrocycles"),
    CASES,
    ids=[case[0] for case in CASES],
)
def test_functional_group_rebuilds_and_matches_the_sdf_oracle(
    label: str, structure_id: str, smiles: str, untyped_macrocycles: bool
):
    preparation, pdbqt, result = rebuild_case(smiles, structure_id, untyped_macrocycles)
    record = result.record
    assert result.status == STATUS_REBUILT
    assert result.reason_codes == ()
    assert rebuild_record_problems(record) == []
    if untyped_macrocycles:
        # Observed: the untyped macrocycle writes a Flexibility Score REMARK and a TORSDOF
        # that differs from the branch count, recorded as a note instead of a failure.
        assert any(
            line.startswith("REMARK Flexibility Score")
            for line in pdbqt.pdbqt.decode("ascii").split("\n")
        )
        assert any("Flexibility Score" in note for note in record["notes"])

    rebuilt = result.molecule
    assert rebuilt is not None
    assert rebuilt.GetNumConformers() == 1
    assert chem.component_count(rebuilt) == 1

    # The SDF oracle (test evidence only, never a rebuild input): match every PDBQT atom
    # to the prepared SDF atom at the same coordinates.
    sdf_molecule = chem.molecule_from_sdf(preparation.files["ligand_sdf"])
    molecule = record["molecule"]
    rows = molecule["atoms"]
    pdbqt_coordinates = [(row["x"], row["y"], row["z"]) for row in record["structure"]["atoms"]]
    sdf_conformer = sdf_molecule.GetConformer()
    sdf_coordinates = [
        (
            sdf_conformer.GetAtomPosition(index).x,
            sdf_conformer.GetAtomPosition(index).y,
            sdf_conformer.GetAtomPosition(index).z,
        )
        for index in range(sdf_molecule.GetNumAtoms())
    ]
    matched = []
    for pdbqt_index, (x, y, z) in enumerate(pdbqt_coordinates):
        hits = [
            sdf_index
            for sdf_index, (sx, sy, sz) in enumerate(sdf_coordinates)
            if abs(sx - x) <= COORDINATE_TOLERANCE + FLOAT_NOISE
            and abs(sy - y) <= COORDINATE_TOLERANCE + FLOAT_NOISE
            and abs(sz - z) <= COORDINATE_TOLERANCE + FLOAT_NOISE
        ]
        assert len(hits) == 1, (label, pdbqt_index, hits)
        matched.append(hits[0])
    assert len(set(matched)) == len(matched)

    # Element and formal charge, and the hydrogen bookkeeping of every heavy atom.
    pdbqt_of_sdf = {sdf_index: pdbqt_index for pdbqt_index, sdf_index in enumerate(matched)}
    for pdbqt_index, sdf_index in enumerate(matched):
        sdf_atom = sdf_molecule.GetAtomWithIdx(sdf_index)
        row = rows[pdbqt_index]
        assert sdf_atom.GetSymbol() == row["element"]
        assert int(sdf_atom.GetFormalCharge()) == row["formal_charge"]
        if row["element"] != "H":
            sdf_hydrogens = sum(
                1 for neighbour in sdf_atom.GetNeighbors() if neighbour.GetAtomicNum() == 1
            )
            assert sdf_hydrogens == row["retained_hydrogens"] + row["merged_hydrogens"]

    # The SDF bonds among the matched atoms equal the rebuilt bonds in order and
    # aromaticity, and the whole molecule reads as the same canonical SMILES. Bonds to
    # merged hydrogens stay out: their atoms have no PDBQT atom under the default merge
    # setting, and the rebuild counts them as merged_hydrogens instead.
    sdf_bond_types: dict[tuple[int, int], str] = {}
    for bond in sdf_molecule.GetBonds():
        begin, end = int(bond.GetBeginAtomIdx()), int(bond.GetEndAtomIdx())
        if begin not in pdbqt_of_sdf or end not in pdbqt_of_sdf:
            continue
        key = tuple(sorted((pdbqt_of_sdf[begin], pdbqt_of_sdf[end])))
        assert key not in sdf_bond_types
        sdf_bond_types[key] = bond_type_of(bond)
    assert molecule["bond_count"] == len(sdf_bond_types) == len(molecule["bonds"])
    for bond in molecule["bonds"]:
        key = (bond["atom_1"], bond["atom_2"])
        assert sdf_bond_types[key] == bond["bond_type"]
    assert chem.canonical_smiles(sdf_molecule) == molecule["smiles"]
