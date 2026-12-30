"""The M3.2 RDKit primitives for ligand states and conformers (rnp.structures.chem).

Tests that need RDKit use the `chem` fixture: without RDKit they are skipped, unless the
environment variable RNP_REQUIRE_CHEM is 1 (CI sets it), in which case a missing RDKit is a
failure, not a skip.
"""

from __future__ import annotations

import os
import sys

import pytest

from rnp.structures import ChemUnavailable, StructureError, describe_smiles
from rnp.structures.chem import (
    canonical_ranks,
    canonical_smiles,
    embed,
    explicit_hydrogen_count,
    formal_charge,
    fragment,
    heavy_atom_rmsd,
    molecule_from_component,
    molecule_from_sdf,
    molecule_from_smiles,
    optimize,
    quiet_toolkit,
    rotatable_bond_count,
    sdf_bytes,
    smarts_atom_count,
    smiles_atom_count,
    stereo_counts,
    stereo_elements,
    stereo_from_coordinates,
    symmetry_ranks,
    with_coordinates,
    with_hydrogens,
)


@pytest.fixture
def chem():
    try:
        import rdkit  # noqa: F401
    except ImportError:
        if os.environ.get("RNP_REQUIRE_CHEM") == "1":
            pytest.fail("RDKit is required (RNP_REQUIRE_CHEM=1) but is not installed")
        pytest.skip("RDKit is not installed (optional extra 'chem')")


def embedded(smiles: str, seed: int = 17):
    molecule = with_hydrogens(molecule_from_smiles(smiles))
    assert embed(molecule, seed) is True
    return molecule


# (S)-lactate with every hydrogen explicit, built from component tables and synthetic coordinates.
LACTATE_ATOMS = [
    ("C1", "C", 0),
    ("C2", "C", 0),
    ("O1", "O", 0),
    ("C3", "C", 0),
    ("O2", "O", 0),
    ("O3", "O", -1),
    ("H1", "H", 0),
    ("H2", "H", 0),
    ("H3", "H", 0),
    ("H4", "H", 0),
    ("H5", "H", 0),
]
LACTATE_BONDS = [
    ("C1", "C2", "SING", False),
    ("C2", "O1", "SING", False),
    ("C2", "C3", "SING", False),
    ("C3", "O2", "DOUB", False),
    ("C3", "O3", "SING", False),
    ("C1", "H1", "SING", False),
    ("C1", "H2", "SING", False),
    ("C1", "H3", "SING", False),
    ("C2", "H4", "SING", False),
    ("O1", "H5", "SING", False),
]
LACTATE_COORDINATES = [
    (0.866, -0.5, 0.0),
    (0.0, 0.0, 0.0),
    (0.0, 1.0, 0.0),
    (-0.866, -0.5, 0.0),
    (-1.5, -1.2, 0.0),
    (-1.0, 0.6, 0.0),
    (1.5, -1.0, 0.8),
    (1.5, -1.0, -0.8),
    (1.2, 0.2, 0.3),
    (0.0, 0.0, -1.0),
    (0.0, 1.8, 0.4),
]


def benzene_component(aromatic_order: bool):
    atoms = [(f"C{index}", "C", 0) for index in range(1, 7)]
    atoms += [(f"H{index}", "H", 0) for index in range(1, 7)]
    bonds = []
    for index in range(1, 7):
        neighbour = index % 6 + 1
        if aromatic_order:
            bonds.append((f"C{index}", f"C{neighbour}", "AROM", True))
        else:
            order = "DOUB" if index % 2 else "SING"
            bonds.append((f"C{index}", f"C{neighbour}", order, True))
    bonds += [(f"C{index}", f"H{index}", "SING", False) for index in range(1, 7)]
    return atoms, bonds


# --- determinism and SD output -------------------------------------------------------------------
@pytest.mark.parametrize(
    "smiles",
    ["CCO", "C[C@H](N)C(=O)O", "C/C=C/C", "c1ccccc1O"],
    ids=["ethanol", "chiral", "double-bond", "aromatic"],
)
def test_same_seed_gives_byte_identical_sdf(chem, smiles):
    first = embedded(smiles, seed=17)
    second = embedded(smiles, seed=17)
    first_bytes = sdf_bytes(first, "ligand")
    assert sdf_bytes(second, "ligand") == first_bytes
    assert sdf_bytes(first, "ligand") == first_bytes


def test_sdf_bytes_has_a_title_line_and_lf_only(chem):
    molecule = embedded("CCO")
    molecule.SetProp("_Name", "original")
    molecule.SetProp("note", "not-written")
    data = sdf_bytes(molecule, "ethanol-sdf")
    lines = data.split(b"\n")
    assert lines[0] == b"ethanol-sdf"
    assert lines[1] == b"     RDKit          3D"
    assert b"RDKit          3D" in data
    assert b"\r" not in data
    assert data.endswith(b"$$$$\n")
    assert data.count(b"$$$$") == 1
    assert b"note" not in data and b"not-written" not in data
    assert molecule.GetProp("_Name") == "original"


def test_different_seeds_give_different_sdf_for_a_flexible_molecule(chem):
    first = sdf_bytes(embedded("CCCCOCC", seed=17), "ligand")
    second = sdf_bytes(embedded("CCCCOCC", seed=18), "ligand")
    assert first != second


def test_sdf_bytes_round_trip_keeps_atom_count_and_stereo(chem):
    import rdkit
    from rdkit import Chem

    molecule = embedded("C[C@H](N)C(=O)O")
    data = sdf_bytes(molecule, "alanine")
    with rdkit.rdBase.BlockLogs():
        parsed = Chem.MolFromMolBlock(data.decode("utf-8"), removeHs=False)
    assert parsed is not None
    assert parsed.GetNumAtoms() == molecule.GetNumAtoms()
    assert canonical_smiles(parsed) == canonical_smiles(molecule)
    assert canonical_smiles(parsed) == "C[C@H](N)C(=O)O"


# --- molecules, fragments, charges ---------------------------------------------------------------
def test_molecule_from_smiles_parses_without_explicit_hydrogens(chem):
    molecule = molecule_from_smiles("OCC")
    assert explicit_hydrogen_count(molecule) == 0
    assert canonical_smiles(molecule) == "CCO"
    assert formal_charge(molecule) == 0


@pytest.mark.parametrize(
    "smiles",
    ["", " ", "CC O", "\tCCO", "CCO\n", "not a smiles", "C1CC", "[Xx]"],
    ids=["empty", "space", "inner-space", "tab", "newline", "words", "broken", "unknown-element"],
)
def test_molecule_from_smiles_refuses_bad_input(chem, smiles):
    with pytest.raises(StructureError):
        molecule_from_smiles(smiles)


def test_canonical_smiles_is_isomeric_and_drops_hydrogens(chem):
    assert canonical_smiles(molecule_from_smiles("OCC")) == "CCO"
    assert canonical_smiles(with_hydrogens(molecule_from_smiles("CCO"))) == "CCO"
    assert canonical_smiles(molecule_from_smiles("C[C@H](N)C(=O)O")) == "C[C@H](N)C(=O)O"
    assert canonical_smiles(molecule_from_smiles("C[C@@H](N)C(=O)O")) == "C[C@@H](N)C(=O)O"
    cis = canonical_smiles(molecule_from_smiles("C/C=C\\C"))
    trans = canonical_smiles(molecule_from_smiles("C/C=C/C"))
    assert cis != trans


@pytest.mark.parametrize(
    "smiles, charge",
    [
        ("CCO", 0),
        ("CC(=O)[O-]", -1),
        ("C[N+](C)(C)C", 1),
        ("CC(=O)[O-].[Na+]", 0),
        ("[NH4+].[Cl-]", 0),
    ],
    ids=["neutral", "anion", "cation", "salt", "ammonium-salt"],
)
def test_formal_charge(chem, smiles, charge):
    assert formal_charge(molecule_from_smiles(smiles)) == charge


def test_fragment_returns_sanitized_copies_and_keeps_the_input(chem):
    salt = molecule_from_smiles("CC(=O)[O-].[Na+]")
    before = canonical_smiles(salt)
    anion = fragment(salt, 0)
    cation = fragment(salt, 1)
    assert canonical_smiles(anion) == "CC(=O)[O-]"
    assert formal_charge(anion) == -1
    assert canonical_smiles(cation) == "[Na+]"
    assert formal_charge(cation) == 1
    assert canonical_smiles(salt) == before


@pytest.mark.parametrize(
    "index",
    [-1, 2, 3, True, False, "0", 0.0, None],
    ids=["negative", "count", "beyond", "bool-true", "bool-false", "text", "float", "none"],
)
def test_fragment_index_errors(chem, index):
    salt = molecule_from_smiles("CC(=O)[O-].[Na+]")
    with pytest.raises(ValueError):
        fragment(salt, index)


# --- component tables ----------------------------------------------------------------------------
def test_component_builds_chiral_lactate_and_reads_stereo_from_coordinates(chem):
    component = molecule_from_component(LACTATE_ATOMS, LACTATE_BONDS)
    assert [atom.GetSymbol() for atom in component.GetAtoms()] == [
        symbol for _, symbol, _ in LACTATE_ATOMS
    ]
    assert [atom.GetFormalCharge() for atom in component.GetAtoms()] == [
        charge for _, _, charge in LACTATE_ATOMS
    ]
    assert component.GetNumConformers() == 0
    assert explicit_hydrogen_count(component) == 5
    assert formal_charge(component) == -1

    positioned = with_coordinates(component, LACTATE_COORDINATES)
    assert component.GetNumConformers() == 0
    stereo_from_coordinates(positioned)
    assert canonical_smiles(positioned) == canonical_smiles(
        molecule_from_smiles("C[C@H](O)C(=O)[O-]")
    )
    assert canonical_smiles(positioned) == "C[C@H](O)C(=O)[O-]"
    assert stereo_counts(positioned) == (1, 1)


def test_component_normalizes_element_symbols_and_bond_order_case(chem):
    atoms = [("C1", "C", 0), ("CL1", "CL", 0), ("H1", "H", 0), ("H2", "H", 0), ("H3", "H", 0)]
    bonds = [
        ("C1", "CL1", "sing", False),
        ("C1", "H1", "sing", False),
        ("C1", "H2", "sing", False),
        ("C1", "H3", "sing", False),
    ]
    molecule = molecule_from_component(atoms, bonds)
    assert [atom.GetSymbol() for atom in molecule.GetAtoms()] == ["C", "Cl", "H", "H", "H"]
    assert canonical_smiles(molecule) == "CCl"


def test_component_aromatic_and_alternating_benzene_give_the_same_smiles(chem):
    atoms, aromatic_bonds = benzene_component(aromatic_order=True)
    _, alternating_bonds = benzene_component(aromatic_order=False)
    aromatic = molecule_from_component(atoms, aromatic_bonds)
    alternating = molecule_from_component(atoms, alternating_bonds)
    assert canonical_smiles(aromatic) == "c1ccccc1"
    assert canonical_smiles(alternating) == canonical_smiles(aromatic)


def test_component_refuses_deuterium_with_a_clear_message(chem):
    with pytest.raises(StructureError) as caught:
        molecule_from_component([("D1", "D", 0)], [])
    message = str(caught.value).lower()
    assert "deuterium" in message and "not supported" in message


@pytest.mark.parametrize(
    "atoms, bonds, message_start",
    [
        (
            [("C1", "C", 0), ("O1", "O", 0)],
            [("C1", "O1", "SING", False), ("C1", "ZZ", "SING", False)],
            "",
        ),
        ([("C1", "C", 0), ("C1", "C", 0)], [], ""),
        ([("C1", "C", 0)], [("C1", "C1", "SING", False)], ""),
        (
            [("C1", "C", 0), ("O1", "O", 0)],
            [("C1", "O1", "SING", False), ("O1", "C1", "SING", False)],
            "",
        ),
        ([("C1", "C", 0), ("O1", "O", 0)], [("C1", "O1", "QUAD", False)], ""),
        ([("X1", "Xx", 0)], [], ""),
        (
            [
                ("C1", "C", 0),
                ("H1", "H", 0),
                ("H2", "H", 0),
                ("H3", "H", 0),
                ("H4", "H", 0),
                ("H5", "H", 0),
            ],
            [
                ("C1", "H1", "SING", False),
                ("C1", "H2", "SING", False),
                ("C1", "H3", "SING", False),
                ("C1", "H4", "SING", False),
                ("C1", "H5", "SING", False),
            ],
            "component cannot be sanitized",
        ),
    ],
    ids=[
        "unknown-atom-id",
        "duplicate-atom-id",
        "self-bond",
        "repeated-pair",
        "bad-bond-order",
        "bad-element",
        "unsanitizable-valence",
    ],
)
def test_component_errors_are_explicit(chem, atoms, bonds, message_start):
    with pytest.raises(StructureError) as caught:
        molecule_from_component(atoms, bonds)
    assert str(caught.value)
    if message_start:
        assert str(caught.value).startswith(message_start)


# --- hydrogens, coordinates, stereo --------------------------------------------------------------
def test_with_hydrogens_adds_hydrogens_and_drops_the_existing_conformer(chem):
    base = molecule_from_smiles("CCO")
    assert embed(base, 17) is True
    assert base.GetNumConformers() == 1
    hydrogenated = with_hydrogens(base)
    assert hydrogenated is not base
    assert base.GetNumConformers() == 1
    assert hydrogenated.GetNumConformers() == 0
    assert hydrogenated.GetNumAtoms() == 9
    assert explicit_hydrogen_count(hydrogenated) == 6
    assert [atom.GetSymbol() for atom in hydrogenated.GetAtoms()] == ["C", "C", "O"] + ["H"] * 6


def test_with_coordinates_sets_one_3d_conformer_and_keeps_the_input(chem):
    molecule = molecule_from_smiles("CCO")
    coordinates = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)]
    first = with_coordinates(molecule, coordinates)
    assert molecule.GetNumConformers() == 0
    assert first.GetNumConformers() == 1
    conformer = first.GetConformer()
    assert conformer.Is3D()
    assert conformer.GetNumAtoms() == 3
    for index, expected in enumerate(coordinates):
        position = conformer.GetAtomPosition(index)
        assert (position.x, position.y, position.z) == pytest.approx(expected)

    replacement = [(2.0, 0.0, 0.0), (3.0, 0.0, 0.0), (2.0, 1.0, 0.0)]
    second = with_coordinates(first, replacement)
    assert first.GetNumConformers() == 1
    assert second.GetNumConformers() == 1
    moved = second.GetConformer().GetAtomPosition(0)
    assert (moved.x, moved.y, moved.z) == pytest.approx((2.0, 0.0, 0.0))


@pytest.mark.parametrize(
    "coordinates",
    [
        [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)],
        [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (2.0, 0.0, 0.0), (3.0, 0.0, 0.0)],
        [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (float("nan"), 0.0, 0.0)],
        [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (float("inf"), 0.0, 0.0)],
        [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, float("-inf"), 0.0)],
        [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0)],
        [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), "abc"],
    ],
    ids=["too-few", "too-many", "nan", "inf", "negative-inf", "short-triple", "text"],
)
def test_with_coordinates_refuses_bad_coordinates(chem, coordinates):
    with pytest.raises(StructureError):
        with_coordinates(molecule_from_smiles("CCO"), coordinates)


def test_stereo_counts_match_describe_smiles(chem):
    smiles_list = [
        "CCO",
        "C[C@H](N)C(=O)O",
        "CC(N)C(=O)O",
        "C[C@H](O)C(C)N",
        "C/C=C/C",
        "C/C=C\\C",
        "CC=CC",
        "c1ccccc1O",
    ]
    for smiles in smiles_list:
        info = describe_smiles(smiles)
        assert stereo_counts(molecule_from_smiles(smiles)) == (
            info.stereo_elements_specified,
            info.stereo_elements_total,
        )


def test_stereo_elements_reports_specified_and_unspecified_centres(chem):
    specified = stereo_elements(molecule_from_smiles("C[C@H](N)C(=O)O"))
    assert len(specified) == 1
    assert specified[0]["type"] == "Atom_Tetrahedral"
    assert specified[0]["center"] == 1
    assert specified[0]["specified"] is True
    assert specified[0]["descriptor"] != "NoValue"
    assert stereo_counts(molecule_from_smiles("C[C@H](N)C(=O)O")) == (1, 1)

    unspecified = stereo_elements(molecule_from_smiles("CC(N)C(=O)O"))
    assert unspecified == (
        {"type": "Atom_Tetrahedral", "center": 1, "specified": False, "descriptor": "NoValue"},
    )
    assert stereo_counts(molecule_from_smiles("CC(N)C(=O)O")) == (0, 1)


@pytest.mark.parametrize(
    "smiles, specified, descriptor, counts",
    [
        ("C/C=C/C", True, "Bond_Trans", (1, 1)),
        ("C/C=C\\C", True, "Bond_Cis", (1, 1)),
        ("CC=CC", False, "NoValue", (0, 1)),
    ],
    ids=["trans", "cis", "unspecified"],
)
def test_stereo_elements_reports_double_bond_cis_trans(chem, smiles, specified, descriptor, counts):
    elements = stereo_elements(molecule_from_smiles(smiles))
    assert len(elements) == 1
    assert elements[0]["type"] == "Bond_Double"
    assert elements[0]["center"] == 1
    assert elements[0]["specified"] is specified
    assert elements[0]["descriptor"] == descriptor
    assert stereo_counts(molecule_from_smiles(smiles)) == counts


def test_stereo_elements_are_sorted_by_type_then_center(chem):
    elements = stereo_elements(molecule_from_smiles("C/C=C/[C@H](O)C"))
    assert [(element["type"], element["center"]) for element in elements] == [
        ("Atom_Tetrahedral", 3),
        ("Bond_Double", 1),
    ]
    assert all(element["specified"] for element in elements)


@pytest.mark.parametrize("smiles", ["CC(N)C(=O)O", "CC=CC"], ids=["chiral-centre", "double-bond"])
def test_stereo_from_coordinates_specifies_every_potential_element(chem, smiles):
    molecule = with_hydrogens(molecule_from_smiles(smiles))
    assert all(not element["specified"] for element in stereo_elements(molecule))
    assert embed(molecule, 17) is True
    stereo_from_coordinates(molecule)
    elements = stereo_elements(molecule)
    assert elements
    assert all(element["specified"] for element in elements)
    specified, total = stereo_counts(molecule)
    assert specified == total == len(elements)


def test_stereo_from_coordinates_requires_exactly_one_conformer(chem):
    import rdkit
    from rdkit import Chem
    from rdkit.Geometry import Point3D

    molecule = with_hydrogens(molecule_from_smiles("CC(N)C(=O)O"))
    with pytest.raises(StructureError):
        stereo_from_coordinates(molecule)
    assert embed(molecule, 17) is True
    with rdkit.rdBase.BlockLogs():
        extra = Chem.Conformer(molecule.GetNumAtoms())
        for index in range(molecule.GetNumAtoms()):
            extra.SetAtomPosition(index, Point3D(0.0, 0.0, 0.0))
        molecule.AddConformer(extra, assignId=True)
    assert molecule.GetNumConformers() == 2
    with pytest.raises(StructureError):
        stereo_from_coordinates(molecule)


# --- embedding and optimisation ------------------------------------------------------------------
def test_embed_adds_one_3d_conformer_to_a_conformer_free_molecule(chem):
    molecule = with_hydrogens(molecule_from_smiles("CCO"))
    assert molecule.GetNumConformers() == 0
    assert embed(molecule, 17) is True
    assert molecule.GetNumConformers() == 1
    assert molecule.GetConformer().Is3D()


@pytest.mark.parametrize("seed", [0, 1, 17, 2**31 - 1], ids=["zero", "one", "17", "maximum"])
def test_embed_accepts_the_documented_seed_range(chem, seed):
    molecule = with_hydrogens(molecule_from_smiles("CCO"))
    assert embed(molecule, seed) is True


@pytest.mark.parametrize(
    "seed",
    [-1, 2**31, True, False, "17", 17.0, None],
    ids=["negative", "too-large", "bool-true", "bool-false", "text", "float", "none"],
)
def test_embed_refuses_bad_seeds(chem, seed):
    with pytest.raises(ValueError):
        embed(with_hydrogens(molecule_from_smiles("CCO")), seed)


def test_embed_refuses_a_molecule_that_already_has_a_conformer(chem):
    molecule = with_hydrogens(molecule_from_smiles("CCO"))
    assert embed(molecule, 17) is True
    before = sdf_bytes(molecule, "ligand")
    with pytest.raises(StructureError):
        embed(molecule, 17)
    assert molecule.GetNumConformers() == 1
    assert sdf_bytes(molecule, "ligand") == before


def test_embed_returns_false_when_the_toolkit_reports_no_conformer(chem, monkeypatch):
    from rdkit.Chem import AllChem

    molecule = with_hydrogens(molecule_from_smiles("CCO"))
    monkeypatch.setattr(AllChem, "EmbedMolecule", lambda *args, **kwargs: -1)
    assert embed(molecule, 17) is False
    assert molecule.GetNumConformers() == 0


def test_embed_converts_toolkit_exceptions(chem, monkeypatch):
    from rdkit.Chem import AllChem

    def fail(*args, **kwargs):
        raise RuntimeError("embedding failed")

    monkeypatch.setattr(AllChem, "EmbedMolecule", fail)
    with pytest.raises(StructureError) as caught:
        embed(with_hydrogens(molecule_from_smiles("CCO")), 17)
    assert "embedding failed" in str(caught.value)


@pytest.mark.parametrize("force_field", ["mmff94", "mmff94s", "uff"])
def test_optimize_converges_ethanol(chem, force_field):
    molecule = embedded("CCO")
    assert optimize(molecule, force_field) == 0
    assert molecule.GetNumConformers() == 1


def test_optimize_returns_minus_one_when_mmff_has_no_parameters_and_uff_works(chem):
    molecule = embedded("C[Se]C")
    assert optimize(molecule, "mmff94") == -1
    assert optimize(molecule, "mmff94s") == -1
    assert optimize(molecule, "uff") == 0


def test_optimize_returns_minus_one_when_uff_has_no_parameters(chem):
    molecule = embedded("[Fe+2]")
    assert optimize(molecule, "uff") == -1


@pytest.mark.parametrize("force_field", ["mmff94", "uff"])
def test_optimize_reports_not_converged_within_the_default_budget(chem, force_field):
    molecule = embedded("CCCCCCCCCCCC(=O)OCCCCCC")
    assert optimize(molecule, force_field) == 1


@pytest.mark.parametrize(
    "force_field",
    ["MMFF94", "mmff", "mmff94s ", "", None],
    ids=["case-sensitive", "unknown", "trailing-space", "empty", "none"],
)
def test_optimize_refuses_an_unknown_force_field(chem, force_field):
    with pytest.raises(ValueError):
        optimize(with_hydrogens(molecule_from_smiles("CCO")), force_field)


def test_optimize_requires_a_conformer(chem):
    with pytest.raises(StructureError):
        optimize(with_hydrogens(molecule_from_smiles("CCO")), "mmff94")


# --- RMSD and counts -----------------------------------------------------------------------------
ETHANOL_COORDINATES = [
    (0.0, 0.0, 0.0),
    (1.5, 0.0, 0.0),
    (2.0, 1.0, 0.0),
] + [(0.0, 0.0, 1.0)] * 6


def test_heavy_atom_rmsd_is_zero_for_identical_coordinates(chem):
    molecule = with_hydrogens(molecule_from_smiles("CCO"))
    left = with_coordinates(molecule, ETHANOL_COORDINATES)
    right = with_coordinates(molecule, ETHANOL_COORDINATES)
    assert heavy_atom_rmsd(left, right) == pytest.approx(0.0)


def test_heavy_atom_rmsd_is_positive_without_superposition(chem):
    molecule = with_hydrogens(molecule_from_smiles("CCO"))
    shifted = [(x + 1.0, y, z) for x, y, z in ETHANOL_COORDINATES]
    left = with_coordinates(molecule, ETHANOL_COORDINATES)
    right = with_coordinates(molecule, shifted)
    assert heavy_atom_rmsd(left, right) == pytest.approx(1.0)


def test_heavy_atom_rmsd_ignores_moved_hydrogens(chem):
    molecule = with_hydrogens(molecule_from_smiles("CCO"))
    heavy = [(0.0, 0.0, 0.0), (1.5, 0.0, 0.0), (2.0, 1.0, 0.0)]
    left = with_coordinates(molecule, heavy + [(0.0, 0.0, 1.0)] * 6)
    right = with_coordinates(molecule, heavy + [(10.0 + index, 20.0, 30.0) for index in range(6)])
    assert heavy_atom_rmsd(left, right) == pytest.approx(0.0)


def test_heavy_atom_rmsd_refuses_different_heavy_atom_counts(chem):
    ethanol = with_hydrogens(molecule_from_smiles("CCO"))
    methanol = with_hydrogens(molecule_from_smiles("CO"))
    left = with_coordinates(ethanol, ETHANOL_COORDINATES)
    right = with_coordinates(methanol, [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)] + [(0.0, 0.0, 1.0)] * 4)
    with pytest.raises(StructureError):
        heavy_atom_rmsd(left, right)


def test_heavy_atom_rmsd_requires_single_conformers(chem):
    molecule = with_hydrogens(molecule_from_smiles("CCO"))
    positioned = with_coordinates(molecule, ETHANOL_COORDINATES)
    with pytest.raises(StructureError):
        heavy_atom_rmsd(molecule, positioned)
    with pytest.raises(StructureError):
        heavy_atom_rmsd(positioned, molecule)


def test_explicit_hydrogen_and_rotatable_bond_counts(chem):
    ethanol = molecule_from_smiles("CCO")
    assert explicit_hydrogen_count(ethanol) == 0
    assert rotatable_bond_count(ethanol) == 0
    hydrogenated = with_hydrogens(ethanol)
    assert explicit_hydrogen_count(hydrogenated) == 6
    assert rotatable_bond_count(molecule_from_smiles("CCCCOCC")) > 0


def test_symmetry_ranks_group_equivalent_hydrogens(chem):
    # M3.3.3 added this primitive: hydrogens interchangeable by symmetry share one rank.
    hydrogenated = with_hydrogens(molecule_from_smiles("CCO"))
    ranks = symmetry_ranks(hydrogenated)
    assert len(ranks) == hydrogenated.GetNumAtoms()
    # AddHs appends: methyl H at 3, 4, 5; methylene H at 6, 7; hydroxyl H at 8.
    assert len({ranks[3], ranks[4], ranks[5]}) == 1
    assert len({ranks[6], ranks[7]}) == 1
    assert len({ranks[3], ranks[6], ranks[8]}) == 3
    chiral = with_hydrogens(molecule_from_smiles("C[C@H](F)O"))
    chiral_ranks = symmetry_ranks(chiral)
    centre_hydrogen = next(
        atom.GetIdx()
        for atom in chiral.GetAtoms()
        if atom.GetSymbol() == "H" and atom.GetNeighbors()[0].GetIdx() == 1
    )
    # A chiral centre's hydrogen is in a class of its own.
    assert sum(1 for rank in chiral_ranks if rank == chiral_ranks[centre_hydrogen]) == 1


def test_canonical_ranks_identify_atoms_across_two_parses(chem):
    # M3.3.3 added this primitive: two parses of the same molecule (the registered SMILES
    # and the canonical SMILES Meeko writes into a PDBQT REMARK) agree rank for rank.
    first = molecule_from_smiles("C[C@H](F)O")
    second = molecule_from_smiles(canonical_smiles(first))
    first_ranks = canonical_ranks(first)
    second_ranks = canonical_ranks(second)
    assert len(first_ranks) == first.GetNumAtoms()
    assert sorted(first_ranks) == sorted(second_ranks) == list(range(first.GetNumAtoms()))
    for rank in first_ranks:
        assert first.GetAtomWithIdx(first_ranks.index(rank)).GetSymbol() == (
            second.GetAtomWithIdx(second_ranks.index(rank)).GetSymbol()
        )
    # Symmetric atoms keep distinct ranks under breakTies=True.
    assert len(set(canonical_ranks(with_hydrogens(molecule_from_smiles("c1ccccc1O"))))) == 13


# --- what happens without RDKit ------------------------------------------------------------------
@pytest.fixture
def no_rdkit(monkeypatch):
    """Make `import rdkit` fail, whether or not RDKit is installed."""
    monkeypatch.setitem(sys.modules, "rdkit", None)


@pytest.mark.parametrize(
    "call",
    [
        lambda: molecule_from_smiles("CCO"),
        lambda: fragment(None, 0),
        lambda: canonical_smiles(None),
        lambda: formal_charge(None),
        lambda: molecule_from_component([("C1", "C", 0)], []),
        lambda: with_hydrogens(None),
        lambda: with_coordinates(None, []),
        lambda: stereo_from_coordinates(None),
        lambda: stereo_elements(None),
        lambda: stereo_counts(None),
        lambda: embed(None, 17),
        lambda: optimize(None, "mmff94"),
        lambda: heavy_atom_rmsd(None, None),
        lambda: sdf_bytes(None, "ligand"),
        lambda: explicit_hydrogen_count(None),
        lambda: rotatable_bond_count(None),
        lambda: smarts_atom_count("CCCC"),
        lambda: quiet_toolkit().__enter__(),
        lambda: molecule_from_sdf(b"$$$$\n"),
        lambda: smiles_atom_count("CCCC"),
        lambda: symmetry_ranks(None),
        lambda: canonical_ranks(None),
    ],
    ids=[
        "molecule_from_smiles",
        "fragment",
        "canonical_smiles",
        "formal_charge",
        "molecule_from_component",
        "with_hydrogens",
        "with_coordinates",
        "stereo_from_coordinates",
        "stereo_elements",
        "stereo_counts",
        "embed",
        "optimize",
        "heavy_atom_rmsd",
        "sdf_bytes",
        "explicit_hydrogen_count",
        "rotatable_bond_count",
        "smarts_atom_count",
        "quiet_toolkit",
        "molecule_from_sdf",
        "smiles_atom_count",
        "symmetry_ranks",
        "canonical_ranks",
    ],
)
def test_without_rdkit_every_new_primitive_is_a_clear_run_error(no_rdkit, call):
    with pytest.raises(ChemUnavailable):
        call()


def test_molecule_from_sdf_and_smiles_atom_count_work_with_rdkit(chem):
    molecule = with_hydrogens(molecule_from_smiles("C[C@H](F)O"))
    assert embed(molecule, 11)
    data = sdf_bytes(molecule, "ligand")
    parsed = molecule_from_sdf(data)
    assert parsed.GetNumAtoms() == molecule.GetNumAtoms() == 9
    assert explicit_hydrogen_count(parsed) == explicit_hydrogen_count(molecule)
    assert sdf_bytes(parsed, "ligand") == data
    assert canonical_smiles(parsed) == canonical_smiles(molecule)
    assert canonical_smiles(parsed) != canonical_smiles(molecule_from_smiles("CC(O)F"))
    for bad in (
        b"not an sd file",
        b"\xff\xfe\x00",
        "text",
        data + data,
        data[: -len("$$$$\n")],
        data.replace(b"$$$$\n", b"$$$$\n\n"),
    ):
        with pytest.raises(StructureError):
            molecule_from_sdf(bad)
    assert smiles_atom_count("CCO") == 3
    assert smiles_atom_count("[H]OC([H])([H])C([H])([H])[H]") == 9
    assert smiles_atom_count("[2H]C") == 2
    for bad in ("C1CC", "CC O", "", "   "):
        with pytest.raises(StructureError):
            smiles_atom_count(bad)


def test_quiet_toolkit_and_smarts_atom_count_work_with_rdkit(chem):
    with quiet_toolkit():
        assert smarts_atom_count("CCCC") == 4
    assert smarts_atom_count("[#6]") == 1
    assert smarts_atom_count("[#6:1]-[#6:2]") == 2
    with pytest.raises(StructureError):
        smarts_atom_count("C1CC")
    with pytest.raises(StructureError):
        smarts_atom_count("")


def test_without_rdkit_an_unusable_string_is_still_a_row_problem(no_rdkit):
    with pytest.raises(StructureError):
        molecule_from_smiles("CC O")
