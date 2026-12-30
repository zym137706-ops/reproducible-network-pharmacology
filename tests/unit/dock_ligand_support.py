"""Synthetic helpers for the M3.2 ligand-state and conformer tests.

Everything here is a synthetic engineering fixture, not a G11 scientific decision. The lactate
coordinates were generated once by embedding the SMILES ``C[C@H](O)C(=O)[O-]`` with RDKit and
seed 17; they are written as literal numbers so the tests do not regenerate them. No network
and no research data are involved.
"""

from __future__ import annotations

import hashlib
from collections.abc import Mapping, Sequence
from typing import Any

from test_docking_protocol import rule, synthetic_protocol

from rnp.docking.ligand import FrozenStructure
from rnp.structures import chem

NOW = "2000-01-01T00:00:00Z"


def ligand_protocol(*, rdkit_version: str | None = None, **changes: Any) -> dict[str, Any]:
    """Return a schema-valid synthetic protocol using only the M3.2-supported policies."""
    protocol = synthetic_protocol()
    protocol["tool_versions"]["rdkit"]["version"] = (
        rdkit_version if rdkit_version is not None else chem.toolkit_version()
    )
    ligand = protocol["preparation"]["ligand"]
    ligand.update(
        {
            "source_structure": "registered_structure",
            "protonation_policy": "preserve_registered",
            "protonation_rule": None,
            "target_ph": None,
            "tautomer_policy": "preserve_registered",
            "tautomer_rule": None,
            "max_states_per_structure": 1,
            "stereo_policy": "block_if_unspecified",
            "fragment_policy": "block",
            "fragment_selection_rule": None,
            "charge_difference_policy": "block",
            "charge_difference_rule": None,
            "conformer_count": 2,
            "embedding_seeds": [101, 202],
            "force_field_optimize": True,
            "force_field": "mmff94s",
            "native_control_source": "frozen_mmcif_chem_comp_atom_site",
        }
    )
    ligand.update(changes)
    if "embedding_seeds" in changes:
        ligand["conformer_count"] = len(ligand["embedding_seeds"])
    if ligand["protonation_policy"] in ("explicit_ph_model", "explicit_rule_set"):
        if ligand["protonation_rule"] is None:
            ligand["protonation_rule"] = rule("ligand-protonation")
        if ligand["protonation_policy"] == "explicit_ph_model" and ligand["target_ph"] is None:
            ligand["target_ph"] = 6.8
    if ligand["protonation_policy"] != "explicit_ph_model":
        ligand["target_ph"] = None
    if ligand["tautomer_policy"] == "enumerate_explicit" and ligand["tautomer_rule"] is None:
        ligand["tautomer_rule"] = rule("ligand-tautomer")
    if ligand["fragment_policy"] == "select_explicit_fragment":
        if ligand["fragment_selection_rule"] is None:
            ligand["fragment_selection_rule"] = rule("ligand-fragment-selection")
    else:
        ligand["fragment_selection_rule"] = None
    if ligand["charge_difference_policy"] == "allow_declared_difference":
        if ligand["charge_difference_rule"] is None:
            ligand["charge_difference_rule"] = rule("ligand-charge-difference")
    else:
        ligand["charge_difference_rule"] = None
    if ligand["force_field_optimize"]:
        if ligand["force_field"] is None:
            ligand["force_field"] = "mmff94s"
    else:
        ligand["force_field"] = None
    return protocol


def registry_row(
    smiles: str,
    structure_id: str = "STR0001",
    *,
    status: str = "current",
    superseded_by: str = "",
    **overrides: str,
) -> dict[str, str]:
    """Build one registry row whose derived values come from the real toolkit."""
    info = chem.describe_smiles(smiles)
    row = {
        "structure_id": structure_id,
        "compound_id": "CMP0001",
        "smiles": smiles,
        "inchikey": info.inchikey,
        "connectivity_block": info.connectivity_block,
        "formula": info.formula,
        "net_charge": str(info.net_charge),
        "fragment_count": str(info.fragment_count),
        "stereo_status": info.stereo_status,
        "stereo_elements_specified": str(info.stereo_elements_specified),
        "stereo_elements_total": str(info.stereo_elements_total),
        "standardization": "not_performed",
        "toolkit": "rdkit",
        "toolkit_version": chem.toolkit_version(),
        "rule_version": "v0.2.0-structure-registry",
        "status": status,
        "superseded_by": superseded_by,
        "first_seen_utc": NOW,
        "last_seen_utc": NOW,
    }
    row.update(overrides)
    return row


def registered_source(structure_id: str = "STR0001") -> dict[str, str]:
    return {"kind": "registered_structure", "structure_id": structure_id}


def control_source(
    sha256: str,
    *,
    pdb_id: str = "9ZZZ",
    comp_id: str = "LIG",
    label_asym_id: str = "L",
) -> dict[str, str]:
    return {
        "kind": "frozen_control",
        "pdb_id": pdb_id,
        "control_comp_id": comp_id,
        "control_label_asym_id": label_asym_id,
        "structure_file_sha256": sha256,
    }


# --- synthetic lactate component and mmCIF ---------------------------------------------------
# (atom_id, type_symbol, charge, x, y, z): S-lactate with all five hydrogens modelled.
LACTATE_ATOMS = (
    ("C1", "C", "0", -1.108, -0.426, 0.373),
    ("C2", "C", "0", 0.155, 0.340, 0.077),
    ("O1", "O", "0", -0.150, 1.366, -0.829),
    ("C3", "C", "0", 1.241, -0.529, -0.429),
    ("O2", "O", "0", 1.522, -0.417, -1.663),
    ("O3", "O", "-1", 1.932, -1.433, 0.393),
    ("H1", "H", "0", -1.065, -0.746, 1.435),
    ("H2", "H", "0", -1.991, 0.220, 0.185),
    ("H3", "H", "0", -1.140, -1.365, -0.227),
    ("H4", "H", "0", 0.497, 0.783, 1.048),
    ("H5", "H", "0", 0.105, 2.207, -0.363),
)
LACTATE_BONDS = (
    ("C1", "C2", "SING", "N"),
    ("C2", "O1", "SING", "N"),
    ("C2", "C3", "SING", "N"),
    ("C3", "O2", "DOUB", "N"),
    ("C3", "O3", "SING", "N"),
    ("C1", "H1", "SING", "N"),
    ("C1", "H2", "SING", "N"),
    ("C1", "H3", "SING", "N"),
    ("C2", "H4", "SING", "N"),
    ("O1", "H5", "SING", "N"),
)
SITE_COLUMNS = (
    "group_pdb",
    "label_atom_id",
    "type_symbol",
    "cartn_x",
    "cartn_y",
    "cartn_z",
    "pdbx_pdb_model_num",
    "label_alt_id",
    "label_comp_id",
    "label_asym_id",
    "occupancy",
)


def default_atom_rows(comp_id: str = "LIG") -> list[dict[str, str]]:
    return [
        {
            "comp_id": comp_id,
            "atom_id": atom_id,
            "type_symbol": symbol,
            "charge": charge,
        }
        for atom_id, symbol, charge, _, _, _ in LACTATE_ATOMS
    ]


def default_bond_rows(comp_id: str = "LIG") -> list[dict[str, str]]:
    return [
        {
            "comp_id": comp_id,
            "atom_id_1": atom_1,
            "atom_id_2": atom_2,
            "value_order": order,
            "pdbx_aromatic_flag": aromatic,
        }
        for atom_1, atom_2, order, aromatic in LACTATE_BONDS
    ]


def default_site_rows(
    comp_id: str = "LIG", label_asym_id: str = "L"
) -> list[dict[str, str]]:
    return [
        {
            "group_pdb": "HETATM",
            "label_atom_id": atom_id,
            "type_symbol": symbol,
            "cartn_x": f"{x:.3f}",
            "cartn_y": f"{y:.3f}",
            "cartn_z": f"{z:.3f}",
            "pdbx_pdb_model_num": "1",
            "label_alt_id": ".",
            "label_comp_id": comp_id,
            "label_asym_id": label_asym_id,
            "occupancy": "1.0",
        }
        for atom_id, symbol, _, x, y, z in LACTATE_ATOMS
    ]


def _loop(category: str, tags: Sequence[str], rows: Sequence[Mapping[str, str]]) -> list[str]:
    lines = ["loop_"]
    lines.extend(f"_{category}.{tag}" for tag in tags)
    for row in rows:
        lines.append(" ".join(str(row[tag]) for tag in tags))
    lines.append("#")
    return lines


def lactate_cif(
    *,
    pdb_id: str = "9ZZZ",
    comp_id: str = "LIG",
    label_asym_id: str = "L",
    atoms: Sequence[Mapping[str, str]] | None = None,
    bonds: Sequence[Mapping[str, str]] | None = None,
    sites: Sequence[Mapping[str, str]] | None = None,
    atom_tags: Sequence[str] | None = None,
    omit_atoms: bool = False,
    omit_bonds: bool = False,
    omit_sites: bool = False,
) -> str:
    """Build one synthetic mmCIF text with a lactate control component.

    ``atom_tags`` restricts the ``_chem_comp_atom`` loop to those columns; passing a sequence
    without ``charge`` writes a component atom table that has no charge column at all.
    """
    atom_rows = default_atom_rows(comp_id) if atoms is None else list(atoms)
    bond_rows = default_bond_rows(comp_id) if bonds is None else list(bonds)
    site_rows = (
        default_site_rows(comp_id, label_asym_id) if sites is None else list(sites)
    )
    columns = (
        ("comp_id", "atom_id", "type_symbol", "charge")
        if atom_tags is None
        else tuple(atom_tags)
    )
    lines = [f"data_{pdb_id}", "#"]
    lines.extend(
        _loop(
            "chem_comp",
            ("id", "type", "formula"),
            [
                {
                    "id": comp_id,
                    "type": "non-polymer",
                    "formula": "C3H5O3",
                }
            ],
        )
    )
    if not omit_atoms:
        lines.extend(_loop("chem_comp_atom", columns, atom_rows))
    if not omit_bonds:
        lines.extend(
            _loop(
                "chem_comp_bond",
                (
                    "comp_id",
                    "atom_id_1",
                    "atom_id_2",
                    "value_order",
                    "pdbx_aromatic_flag",
                ),
                bond_rows,
            )
        )
    if not omit_sites:
        lines.extend(_loop("atom_site", SITE_COLUMNS, site_rows))
    return "\n".join(lines) + "\n"


def frozen_lactate(
    *,
    pdb_id: str = "9ZZZ",
    block_pdb_id: str | None = None,
    comp_id: str = "LIG",
    label_asym_id: str = "L",
    label: str = "synthetic:9ZZZ.cif",
    **cif_kwargs: Any,
) -> tuple[FrozenStructure, dict[str, str]]:
    """Return the frozen bytes and the matching frozen_control ligand_source.

    ``block_pdb_id`` overrides the ``data_`` block name inside the bytes while
    ``pdb_id`` stays what the ligand_source declares, so tests can cover a block whose name
    differs from the declaration (or whose name is only lower case).
    """
    text = lactate_cif(
        pdb_id=pdb_id if block_pdb_id is None else block_pdb_id,
        comp_id=comp_id,
        label_asym_id=label_asym_id,
        **cif_kwargs,
    )
    content = text.encode("utf-8")
    digest = hashlib.sha256(content).hexdigest()
    source = control_source(
        digest, pdb_id=pdb_id, comp_id=comp_id, label_asym_id=label_asym_id
    )
    return FrozenStructure(label=label, content=content), source


# --- monkeypatch wrappers used by the tests --------------------------------------------------
def mirror_embed(original: Any) -> Any:
    """Wrap the adapter's embed() so a successful embedding is mirrored in x."""
    def embedding(molecule: Any, seed: int) -> bool:
        from rdkit.Geometry import Point3D

        ok = original(molecule, seed)
        if ok:
            conformer = molecule.GetConformer()
            for index in range(molecule.GetNumAtoms()):
                point = conformer.GetAtomPosition(index)
                conformer.SetAtomPosition(index, Point3D(-point.x, point.y, point.z))
        return ok

    return embedding


def invert_double_bond_embed(original: Any) -> Any:
    """Wrap embed() so two substituents of the first double bond swap coordinates.

    A mirror image preserves E/Z geometry; swapping two substituents on one double-bond atom
    inverts it, which exercises the double-bond stereo preservation check.
    """
    def embedding(molecule: Any, seed: int) -> bool:
        from rdkit import Chem
        from rdkit.Geometry import Point3D

        ok = original(molecule, seed)
        if ok:
            bond = next(
                bond
                for bond in molecule.GetBonds()
                if bond.GetBondType() == Chem.BondType.DOUBLE
            )
            begin = bond.GetBeginAtom()
            end = bond.GetEndAtom()
            substituents = [
                neighbour
                for neighbour in begin.GetNeighbors()
                if neighbour.GetIdx() != end.GetIdx()
            ]
            if len(substituents) != 2:
                raise AssertionError("expected two substituents on the double bond")
            conformer = molecule.GetConformer()
            first = conformer.GetAtomPosition(substituents[0].GetIdx())
            second = conformer.GetAtomPosition(substituents[1].GetIdx())
            conformer.SetAtomPosition(
                substituents[0].GetIdx(), Point3D(second.x, second.y, second.z)
            )
            conformer.SetAtomPosition(
                substituents[1].GetIdx(), Point3D(first.x, first.y, first.z)
            )
        return ok

    return embedding


def copy_coordinates_embed(template: Any) -> Any:
    """Wrap embed() to place the template's coordinates, forcing RMSD 0 for a control."""
    def embedding(molecule: Any, seed: int) -> bool:
        from rdkit import Chem
        from rdkit.Geometry import Point3D

        if molecule.GetNumConformers() != 0:
            return False
        if molecule.GetNumAtoms() != template.GetNumAtoms():
            return False
        conformer = Chem.Conformer(molecule.GetNumAtoms())
        source = template.GetConformer()
        for index in range(molecule.GetNumAtoms()):
            point = source.GetAtomPosition(index)
            conformer.SetAtomPosition(index, Point3D(point.x, point.y, point.z))
        conformer.Set3D(True)
        molecule.AddConformer(conformer, assignId=True)
        return True

    return embedding


def reverse_keys(value: Any) -> Any:
    """Return a deep copy with every mapping's insertion order reversed."""
    if isinstance(value, Mapping):
        return {key: reverse_keys(value[key]) for key in reversed(list(value))}
    if isinstance(value, list):
        return [reverse_keys(item) for item in value]
    return value


def sdf_atoms_and_coordinates(data: bytes) -> tuple[Any, list[tuple[float, float, float]]]:
    """Parse SD-file bytes and return the molecule and its coordinates in atom order."""
    from rdkit import Chem, rdBase

    with rdBase.BlockLogs():
        molecule = Chem.MolFromMolBlock(data.decode("utf-8"), removeHs=False)
    assert molecule is not None
    conformer = molecule.GetConformer()
    coordinates = []
    for index in range(molecule.GetNumAtoms()):
        point = conformer.GetAtomPosition(index)
        coordinates.append((point.x, point.y, point.z))
    return molecule, coordinates
