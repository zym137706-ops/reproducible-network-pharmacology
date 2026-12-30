"""The only RDKit adapter of the package; imported lazily.

M3.2 adds the toolkit primitives used to prepare ligand states and conformers: component
tables, explicit hydrogens, coordinates, stereochemistry, distance-geometry embedding,
force-field minimisation, RMSD, SD output and atom/bond counts; M3.3.2 adds the SMARTS
atom count used to check rigidify bond indices; M3.3.2.1 adds the strict SD-file reader that
returns the molecule of recorded SD bytes and the atom count of a SMILES string; M3.3.4 adds
the graph builder, Kekulé copy and stereo-assignment copies used by the independent PDBQT
rebuild; M3.3.5 adds the Gasteiger partial charges the seven-item cross-check recomputes on the
prepared molecule. They expose
toolkit mechanics
only; protonation, tautomer, salt, stereo and force-field choices remain researcher decisions.
Determinism policy: no wall-clock time and no unseeded randomness; embedding takes an explicit
seed, atom order is never rearranged, and SD output is byte-stable for the same molecule and
seed. Invalid arguments raise ``ValueError`` and molecule/toolkit failures raise
``StructureError``; nothing mutates a caller's molecule unless its docstring says "in place".
"""

from __future__ import annotations

import contextlib
import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

from ..errors import InputError

TOOLKIT = "rdkit"


class ChemUnavailable(InputError):
    """RDKit is needed but the optional ``chem`` extra is not installed."""

    def __init__(self) -> None:
        super().__init__(
            "RDKit is not installed, so a new structure cannot be registered",
            details=[
                "install the optional extra with: uv sync --extra chem",
                "or, with an installed wheel, install it again with the extra: "
                'pip install "<path to the wheel file>[chem]"',
            ],
        )


class StructureError(Exception):
    """One structure cannot be read, built or prepared; a per-structure problem, not a run error."""


@dataclass(frozen=True)
class StructureInfo:
    """The identifiers and counts derived from one SMILES string, without standardization."""

    smiles: str
    inchikey: str
    connectivity_block: str
    formula: str
    net_charge: int
    fragment_count: int
    stereo_status: str
    stereo_elements_specified: int
    stereo_elements_total: int


def stereo_status(specified: int, total: int) -> str:
    """Classify stereochemistry from the specified and total element counts."""
    if total == 0:
        return "none_present"
    if specified == total:
        return "defined"
    if specified == 0:
        return "undefined"
    return "partially_defined"


def toolkit_version() -> str:
    """Return the installed RDKit version, or raise :class:`ChemUnavailable`."""
    try:
        import rdkit
    except ImportError as exc:
        raise ChemUnavailable() from exc
    return rdkit.rdBase.rdkitVersion


def describe_smiles(smiles: str) -> StructureInfo:
    """Describe one SMILES string with RDKit, without changing the string."""
    if not smiles or any(character.isspace() for character in smiles):
        raise StructureError("a SMILES string must be non-empty and contain no whitespace")
    try:
        import rdkit
        from rdkit import Chem
        from rdkit.Chem import rdMolDescriptors
        from rdkit.Chem.inchi import MolToInchiKey
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            molecule = Chem.MolFromSmiles(smiles)
            if molecule is None:
                raise StructureError("RDKit could not parse the SMILES string")
            inchikey = MolToInchiKey(molecule)
            if not inchikey:
                raise StructureError("RDKit could not derive an InChIKey")
            formula = rdMolDescriptors.CalcMolFormula(molecule)
    except StructureError:
        raise
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not describe the SMILES string") from exc

    fragments = len(Chem.GetMolFrags(molecule))
    elements = Chem.FindPotentialStereo(molecule)
    total = len(elements)
    specified = sum(
        1 for element in elements if element.specified == Chem.StereoSpecified.Specified
    )
    return StructureInfo(
        smiles=smiles,
        inchikey=inchikey,
        connectivity_block=inchikey.split("-")[0],
        formula=formula,
        net_charge=Chem.GetFormalCharge(molecule),
        fragment_count=fragments,
        stereo_status=stereo_status(specified, total),
        stereo_elements_specified=specified,
        stereo_elements_total=total,
    )


def monoisotopic_mass(smiles: str) -> float:
    """Return the neutral monoisotopic mass RDKit computes for one SMILES string.

    Entry B compares every measured mass with this value, never with a mass
    copied from a table or a database record. The string goes through
    :func:`describe_smiles` first, so an unreadable SMILES fails the same way.
    """
    describe_smiles(smiles)
    import rdkit
    from rdkit import Chem
    from rdkit.Chem import Descriptors

    with rdkit.rdBase.BlockLogs():
        molecule = Chem.MolFromSmiles(smiles)
        return float(Descriptors.ExactMolWt(molecule))


def molecule_from_smiles(smiles: str) -> Any:
    """Parse one SMILES string into a sanitized molecule without explicit hydrogens."""
    if not smiles or any(character.isspace() for character in smiles):
        raise StructureError("a SMILES string must be non-empty and contain no whitespace")
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            molecule = Chem.MolFromSmiles(smiles)
            if molecule is None:
                raise StructureError("RDKit could not parse the SMILES string")
            return molecule
    except StructureError:
        raise
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not parse the SMILES string") from exc


def fragment(molecule: Any, index: int) -> Any:
    """Return the index-th connected fragment as a sanitized copy; the input is unchanged."""
    if isinstance(index, bool) or not isinstance(index, int):
        raise ValueError("fragment index must be an integer")
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            fragments = Chem.GetMolFrags(molecule, asMols=True, sanitizeFrags=True)
    except Exception as exc:
        raise StructureError(
            str(exc) or "RDKit could not split the molecule into fragments"
        ) from exc
    if not 0 <= index < len(fragments):
        raise ValueError(f"fragment index {index} is out of range for {len(fragments)} fragment(s)")
    return fragments[index]


def canonical_smiles(molecule: Any) -> str:
    """Return the canonical isomeric SMILES of a copy with explicit hydrogens removed."""
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            without_hydrogens = Chem.RemoveHs(Chem.Mol(molecule))
            return Chem.MolToSmiles(without_hydrogens, isomericSmiles=True)
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not write the canonical SMILES") from exc


def formal_charge(molecule: Any) -> int:
    """Return the net formal charge of a molecule."""
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            return int(Chem.GetFormalCharge(molecule))
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not read the formal charge") from exc


def molecule_from_component(
    atoms: Sequence[tuple[str, str, int]],
    bonds: Sequence[tuple[str, str, str, bool]],
) -> Any:
    """Build a sanitized molecule from wwPDB-style component atom and bond tables.

    Atom order is the order of ``atoms``. Element symbols are normalised like mmCIF
    ``type_symbol`` (first letter upper-case, rest lower-case). Bond orders are ``SING``,
    ``DOUB``, ``TRIP`` and ``AROM`` in any letter case; ``AROM`` flags both atoms and the bond
    aromatic. Deuterium is refused, and unsanitizable valence raises ``StructureError``.
    """
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            periodic_table = Chem.GetPeriodicTable()
            writable = Chem.RWMol()
            atom_indices: dict[str, int] = {}
            for atom_id, element_symbol, charge in atoms:
                if not isinstance(element_symbol, str) or not element_symbol:
                    raise StructureError(
                        f"atom {atom_id!r} has an empty or non-text element symbol"
                    )
                normalized = element_symbol[0].upper() + element_symbol[1:].lower()
                if normalized == "D":
                    raise StructureError(
                        f"atom {atom_id!r}: deuterium (D) is not supported in component tables"
                    )
                try:
                    atomic_number = periodic_table.GetAtomicNumber(normalized)
                except Exception as exc:
                    raise StructureError(
                        f"atom {atom_id!r}: unknown element symbol {element_symbol!r}"
                    ) from exc
                if atomic_number < 1:
                    raise StructureError(
                        f"atom {atom_id!r}: unknown element symbol {element_symbol!r}"
                    )
                if atom_id in atom_indices:
                    raise StructureError(f"duplicate atom id {atom_id!r}")
                if isinstance(charge, bool) or not isinstance(charge, int):
                    raise StructureError(f"atom {atom_id!r}: formal charge must be an integer")
                atom = Chem.Atom(normalized)
                atom.SetFormalCharge(charge)
                atom_indices[atom_id] = writable.AddAtom(atom)

            bond_types = {
                "SING": Chem.BondType.SINGLE,
                "DOUB": Chem.BondType.DOUBLE,
                "TRIP": Chem.BondType.TRIPLE,
            }
            seen_pairs: set[tuple[int, int]] = set()
            for atom_id_1, atom_id_2, order, aromatic in bonds:
                if atom_id_1 not in atom_indices:
                    raise StructureError(f"bond refers to unknown atom id {atom_id_1!r}")
                if atom_id_2 not in atom_indices:
                    raise StructureError(f"bond refers to unknown atom id {atom_id_2!r}")
                if atom_id_1 == atom_id_2:
                    raise StructureError(f"bond connects atom {atom_id_1!r} to itself")
                index_1 = atom_indices[atom_id_1]
                index_2 = atom_indices[atom_id_2]
                pair = (min(index_1, index_2), max(index_1, index_2))
                if pair in seen_pairs:
                    raise StructureError(
                        f"duplicate bond between atoms {atom_id_1!r} and {atom_id_2!r}"
                    )
                seen_pairs.add(pair)
                if not isinstance(order, str) or order.upper() not in {
                    "SING",
                    "DOUB",
                    "TRIP",
                    "AROM",
                }:
                    raise StructureError(f"unknown bond order {order!r}")
                if not isinstance(aromatic, bool):
                    raise StructureError(
                        f"bond between {atom_id_1!r} and {atom_id_2!r}: "
                        "the aromatic flag must be a boolean"
                    )
                upper_order = order.upper()
                if upper_order == "AROM":
                    writable.AddBond(index_1, index_2, Chem.BondType.AROMATIC)
                    bond = writable.GetBondBetweenAtoms(index_1, index_2)
                    bond.SetIsAromatic(True)
                    writable.GetAtomWithIdx(index_1).SetIsAromatic(True)
                    writable.GetAtomWithIdx(index_2).SetIsAromatic(True)
                else:
                    writable.AddBond(index_1, index_2, bond_types[upper_order])
                    writable.GetBondBetweenAtoms(index_1, index_2).SetIsAromatic(aromatic)

            molecule = writable.GetMol()
            try:
                Chem.SanitizeMol(molecule)
            except Exception as exc:
                raise StructureError(f"component cannot be sanitized: {exc}") from exc
            return molecule
    except StructureError:
        raise
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not build the component") from exc


def with_hydrogens(molecule: Any) -> Any:
    """Return a copy with explicit hydrogens and no conformer; coordinates are never carried.

    Any existing conformer is dropped, so embedding starts from scratch rather than reusing
    carried coordinates; this is what guarantees an independently generated start conformer.
    """
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            copy = Chem.Mol(molecule)
            copy.RemoveAllConformers()
            hydrogenated = Chem.AddHs(copy)
            hydrogenated.RemoveAllConformers()
            return hydrogenated
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not add explicit hydrogens") from exc


def with_coordinates(molecule: Any, coordinates: Sequence[tuple[float, float, float]]) -> Any:
    """Return a copy with exactly one 3D conformer built from ``coordinates`` in atom order."""
    try:
        import rdkit
        from rdkit import Chem
        from rdkit.Geometry import Point3D
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            positions = list(coordinates)
            atom_count = molecule.GetNumAtoms()
            if len(positions) != atom_count:
                raise StructureError(
                    f"expected one coordinate triple per atom ({atom_count}), "
                    f"got {len(positions)}"
                )
            points: list[tuple[float, float, float]] = []
            for index, triple in enumerate(positions):
                if isinstance(triple, (str, bytes)):
                    raise StructureError(f"coordinate {index} is not an (x, y, z) triple")
                try:
                    x, y, z = triple
                except (TypeError, ValueError) as exc:
                    raise StructureError(f"coordinate {index} is not an (x, y, z) triple") from exc
                try:
                    point = (float(x), float(y), float(z))
                except (TypeError, ValueError) as exc:
                    raise StructureError(
                        f"coordinate {index} is not a finite number triple"
                    ) from exc
                if not all(math.isfinite(value) for value in point):
                    raise StructureError(f"coordinate {index} is not finite")
                points.append(point)

            copy = Chem.Mol(molecule)
            copy.RemoveAllConformers()
            conformer = Chem.Conformer(atom_count)
            for index, (x, y, z) in enumerate(points):
                conformer.SetAtomPosition(index, Point3D(x, y, z))
            conformer.Set3D(True)
            copy.AddConformer(conformer, assignId=True)
            return copy
    except StructureError:
        raise
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not set the coordinates") from exc


def stereo_from_coordinates(molecule: Any) -> None:
    """Assign stereochemistry from the single 3D conformer, in place."""
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            if molecule.GetNumConformers() != 1:
                raise StructureError("stereo assignment from 3D requires exactly one conformer")
            Chem.AssignStereochemistryFrom3D(molecule)
    except StructureError:
        raise
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not assign stereochemistry from 3D") from exc


def stereo_elements(molecule: Any) -> tuple[dict[str, Any], ...]:
    """Return potential stereo elements sorted by (type, center), without changing the molecule."""
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            elements = [
                {
                    "type": str(element.type),
                    "center": int(element.centeredOn),
                    "specified": element.specified == Chem.StereoSpecified.Specified,
                    "descriptor": str(element.descriptor),
                }
                for element in Chem.FindPotentialStereo(molecule)
            ]
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not find potential stereo elements") from exc
    elements.sort(key=lambda element: (element["type"], element["center"]))
    return tuple(elements)


def stereo_counts(molecule: Any) -> tuple[int, int]:
    """Return (specified, total) potential stereo element counts, as ``describe_smiles`` does."""
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            elements = Chem.FindPotentialStereo(molecule)
            total = len(elements)
            specified = sum(
                1 for element in elements if element.specified == Chem.StereoSpecified.Specified
            )
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not count potential stereo elements") from exc
    return specified, total


def embed(molecule: Any, seed: int) -> bool:
    """Embed one 3D conformer in place with default ETKDG settings and an explicit seed.

    The molecule must have no conformer. Returns True only when the toolkit reports success
    and the molecule then has exactly one conformer; False when no conformer was produced.
    """
    if isinstance(seed, bool) or not isinstance(seed, int):
        raise ValueError("seed must be an integer")
    if not 0 <= seed <= 2**31 - 1:
        raise ValueError("seed must be in the range 0..2147483647")
    try:
        import rdkit
        from rdkit.Chem import AllChem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            if molecule.GetNumConformers() != 0:
                raise StructureError("embedding requires a molecule without a conformer")
            result = AllChem.EmbedMolecule(molecule, randomSeed=seed)
            return result == 0 and molecule.GetNumConformers() == 1
    except StructureError:
        raise
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not embed the molecule") from exc


def optimize(molecule: Any, force_field: str) -> int:
    """Minimise the conformer in place with a named force field and the default iteration budget.

    ``force_field`` is ``mmff94``, ``mmff94s`` or ``uff``. Returns 0 when converged, 1 when not
    converged within the default budget, and -1 when the force field has no parameters for the
    molecule or the optimisation failed.
    """
    if force_field not in {"mmff94", "mmff94s", "uff"}:
        raise ValueError("force_field must be one of: mmff94, mmff94s, uff")
    try:
        import rdkit
        from rdkit.Chem import AllChem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            if molecule.GetNumConformers() < 1:
                raise StructureError("optimisation requires a conformer")
            if force_field == "uff":
                if not AllChem.UFFHasAllMoleculeParams(molecule):
                    return -1
                force_field_object = AllChem.UFFGetMoleculeForceField(molecule)
            else:
                variant = "MMFF94s" if force_field == "mmff94s" else "MMFF94"
                properties = AllChem.MMFFGetMoleculeProperties(molecule, mmffVariant=variant)
                if properties is None:
                    return -1
                force_field_object = AllChem.MMFFGetMoleculeForceField(molecule, properties)
            if force_field_object is None:
                return -1
            return int(force_field_object.Minimize())
    except StructureError:
        raise
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not optimise the molecule") from exc


def heavy_atom_rmsd(first: Any, second: Any) -> float:
    """Return heavy-atom RMSD without superposition, in atom order, between single conformers."""
    try:
        import rdkit
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            first_heavy = [
                atom.GetIdx() for atom in first.GetAtoms() if atom.GetAtomicNum() > 1
            ]
            second_heavy = [
                atom.GetIdx() for atom in second.GetAtoms() if atom.GetAtomicNum() > 1
            ]
            if len(first_heavy) != len(second_heavy):
                raise StructureError(
                    "heavy-atom RMSD requires the same number of heavy atoms "
                    f"({len(first_heavy)} vs {len(second_heavy)})"
                )
            if first.GetNumConformers() != 1 or second.GetNumConformers() != 1:
                raise StructureError("heavy-atom RMSD requires exactly one conformer per molecule")
            if not first_heavy:
                raise StructureError("heavy-atom RMSD requires at least one heavy atom")
            first_conformer = first.GetConformer()
            second_conformer = second.GetConformer()
            total = 0.0
            for first_index, second_index in zip(first_heavy, second_heavy, strict=True):
                first_point = first_conformer.GetAtomPosition(first_index)
                second_point = second_conformer.GetAtomPosition(second_index)
                dx = first_point.x - second_point.x
                dy = first_point.y - second_point.y
                dz = first_point.z - second_point.z
                total += dx * dx + dy * dy + dz * dz
            return math.sqrt(total / len(first_heavy))
    except StructureError:
        raise
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not compute the heavy-atom RMSD") from exc


def sdf_bytes(molecule: Any, name: str) -> bytes:
    """Return deterministic SD-file bytes with title line ``name``, no properties or timestamp."""
    if not isinstance(name, str) or "\n" in name or "\r" in name:
        raise ValueError("name must be a single-line string")
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            copy = Chem.Mol(molecule)
            copy.SetProp("_Name", name)
            block = Chem.MolToMolBlock(copy)
            text = block.replace("\r\n", "\n").replace("\r", "\n") + "$$$$\n"
            return text.encode("utf-8")
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not write the SD file") from exc


def explicit_hydrogen_count(molecule: Any) -> int:
    """Return the number of explicit hydrogen atoms (atomic number 1)."""
    try:
        import rdkit
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            return sum(1 for atom in molecule.GetAtoms() if atom.GetAtomicNum() == 1)
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not count explicit hydrogens") from exc


def rotatable_bond_count(molecule: Any) -> int:
    """Return RDKit's rotatable-bond count with ``CalcNumRotatableBonds`` default options."""
    try:
        import rdkit
        from rdkit.Chem import rdMolDescriptors
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            return int(rdMolDescriptors.CalcNumRotatableBonds(molecule))
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not count rotatable bonds") from exc


@contextlib.contextmanager
def quiet_toolkit():
    """Silence RDKit's C++ logging inside the block.

    Other modules that drive a tool built on RDKit (such as the PDBQT adapter) use this
    instead of importing RDKit themselves. Raises :class:`ChemUnavailable` when RDKit is
    not installed.
    """
    try:
        import rdkit
    except ImportError as exc:
        raise ChemUnavailable() from exc

    with rdkit.rdBase.BlockLogs():
        yield


def smarts_atom_count(smarts: str) -> int:
    """Return the number of atoms in one SMARTS pattern, without matching any molecule.

    The docking preparation adapter uses the count to check that ``rigidify_bonds_indices``
    stay inside the pattern before Meeko is called. An unparsable pattern raises
    ``StructureError``; an empty string is refused the same way (RDKit would accept it as a
    pattern that matches nothing).
    """
    if not isinstance(smarts, str) or not smarts:
        raise StructureError("a SMARTS string must be a non-empty string")
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            pattern = Chem.MolFromSmarts(smarts)
            if pattern is None:
                raise StructureError("RDKit could not parse the SMARTS string")
            return int(pattern.GetNumAtoms())
    except StructureError:
        raise
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not parse the SMARTS string") from exc


def molecule_from_sdf(data: bytes) -> Any:
    """Return the one molecule stored in SD-file bytes, hydrogens kept explicit.

    The docking PDBQT adapter re-reads the recorded SD file with this primitive, so the
    molecule handed to Meeko is the recorded evidence and not an in-memory object that may
    have been edited since. Parsing is strict (sanitized, ``removeHs=False``,
    ``strictParsing=True``) and the bytes must hold exactly one record; anything else raises
    ``StructureError``. The caller's bytes are not changed.
    """
    if not isinstance(data, (bytes, bytearray)):
        raise StructureError("SD-file content must be bytes")
    try:
        text = bytes(data).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise StructureError("SD-file bytes are not UTF-8 text") from exc
    if text.count("$$$$") != 1 or not text.endswith("$$$$\n"):
        raise StructureError("SD-file bytes must hold exactly one record ending with '$$$$'")
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            molecule = Chem.MolFromMolBlock(
                text,
                removeHs=False,
                sanitize=True,
                strictParsing=True,
            )
            if molecule is None:
                raise StructureError("RDKit could not read the SD file")
            return molecule
    except StructureError:
        raise
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not read the SD file") from exc


def _smiles_with_explicit_atoms(smiles: str) -> Any:
    """Return one SMILES string parsed as written; separate explicit hydrogens stay atoms.

    The docking PDBQT adapter uses the atom count as the range of the SMILES atom indices
    carried by a PDBQT ``REMARK SMILES IDX`` record, and the independent PDBQT rebuild uses
    the molecule as the graph the REMARK SMILES declares (Meeko keeps ``[H]`` atoms in that
    SMILES for stereo imines and isotopic hydrogens). RDKit's default parse folds separate
    hydrogens into implicit counts, so they are kept here explicitly. An unparsable or empty
    string raises ``StructureError``.
    """
    if (
        not isinstance(smiles, str)
        or not smiles
        or any(character.isspace() for character in smiles)
    ):
        raise StructureError("a SMILES string must be non-empty and contain no whitespace")
    try:
        import rdkit
        from rdkit import Chem
        from rdkit.Chem import rdmolfiles
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            parameters = rdmolfiles.SmilesParserParams()
            parameters.removeHs = False
            molecule = Chem.MolFromSmiles(smiles, parameters)
            if molecule is None:
                raise StructureError("RDKit could not parse the SMILES string")
            return molecule
    except StructureError:
        raise
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not parse the SMILES string") from exc


def smiles_atom_count(smiles: str) -> int:
    """Count atoms as written, including separate explicit hydrogen atoms."""
    return int(_smiles_with_explicit_atoms(smiles).GetNumAtoms())


def molecule_from_smiles_with_hydrogens(smiles: str) -> Any:
    """Parse one SMILES string into a sanitized molecule, keeping explicit hydrogens as atoms.

    Unlike :func:`molecule_from_smiles`, a hydrogen the SMILES writes as a separate atom
    (``[H]N=C``, ``[2H]``) stays an atom at its written position, so the molecule has exactly
    one atom per atom of the string. The input molecule is never modified; nothing is added.
    """
    return _smiles_with_explicit_atoms(smiles)


def component_count(molecule: Any) -> int:
    """Return the number of connected components (fragments) of a molecule."""
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            return int(len(Chem.GetMolFrags(molecule)))
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not split the molecule") from exc


def source_atom_positions(
    smiles: str, selected_fragment: int | None
) -> tuple[list[int], dict[int, list[int]]]:
    """Return original heavy positions and explicit H positions keyed by original parent."""
    molecule = _smiles_with_explicit_atoms(smiles)
    from rdkit import Chem

    fragments = Chem.GetMolFrags(molecule)
    if selected_fragment is None and len(fragments) == 1:
        selected_fragment = 0
    if type(selected_fragment) is not int or not 0 <= selected_fragment < len(fragments):
        raise StructureError("missing or invalid selected_fragment_index for source SMILES")
    heavy = []
    hydrogens: dict[int, list[int]] = {}
    for index in fragments[selected_fragment]:
        atom = molecule.GetAtomWithIdx(index)
        if atom.GetAtomicNum() != 1:
            heavy.append(index)
            continue
        neighbors = atom.GetNeighbors()
        if len(neighbors) != 1 or neighbors[0].GetAtomicNum() == 1:
            raise StructureError(f"source hydrogen {index} has no unique heavy parent")
        hydrogens.setdefault(neighbors[0].GetIdx(), []).append(index)
    return heavy, hydrogens


def symmetry_ranks(molecule: Any) -> tuple[int, ...]:
    """Return RDKit's symmetry class of every atom, in atom order, without changing it.

    This is ``Chem.CanonicalRankAtoms(molecule, breakTies=False)`` with RDKit's other
    defaults (chirality and isotopes included): atoms that are interchangeable by molecular
    symmetry share the same rank. The docking atom-mapping adapter uses the ranks of explicit
    hydrogens to group the source hydrogens of one heavy atom into equivalence classes. The
    molecule is never modified.
    """
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            ranks = Chem.CanonicalRankAtoms(molecule, breakTies=False)
            return tuple(int(rank) for rank in ranks)
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not rank the molecule") from exc


def canonical_ranks(molecule: Any) -> tuple[int, ...]:
    """Return a unique canonical rank per atom, in atom order, without changing it.

    This is ``Chem.CanonicalRankAtoms(molecule, breakTies=True)`` with RDKit's other
    defaults (chirality and isotopes included): a total order that two parses of the same
    molecule (for example the registered state SMILES and the canonical SMILES Meeko writes
    into a PDBQT REMARK) assign identically, so equal ranks identify the same atom across
    the two atom orders. The docking atom-mapping adapter matches source atoms to Meeko's
    SMILES-order positions through these ranks. The molecule is never modified.
    """
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            ranks = Chem.CanonicalRankAtoms(molecule, breakTies=True)
            return tuple(int(rank) for rank in ranks)
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not rank the molecule") from exc


def kekulized_copy(molecule: Any) -> Any:
    """Return a copy with every aromatic bond kekulized and aromatic flags cleared.

    This is ``Chem.Kekulize(copy, clearAromaticFlags=True)`` on a copy: the independent
    PDBQT rebuild writes the Kekulé bond orders into a fresh molecule so that sanitization
    re-perceives aromaticity from scratch instead of trusting carried flags. A ring system
    the toolkit cannot kekulize raises ``StructureError``. The input molecule is never
    modified.
    """
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            copy = Chem.Mol(molecule)
            Chem.Kekulize(copy, clearAromaticFlags=True)
            return copy
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not kekulize the molecule") from exc


def molecule_from_graph(
    atoms: Sequence[tuple[str, int, int, int]],
    bonds: Sequence[tuple[int, int, str]],
) -> Any:
    """Build a sanitized molecule from atom and bond tables in the given atom order.

    ``atoms`` holds one ``(element, formal_charge, isotope, explicit_hydrogens)`` tuple per
    atom; every atom is created with ``NoImplicit`` so the given hydrogen count is exact and
    no hydrogen is ever added automatically. ``bonds`` holds one ``(index_1, index_2, order)``
    tuple with ``order`` in ``single``/``double``/``triple``; indices must be valid, distinct
    and every pair used at most once. An unknown element or order, a bad index, a duplicate
    bond or an unsanitizable valence raises ``StructureError``. The independent PDBQT
    rebuild uses this primitive to assemble the molecule the PDBQT records describe.
    """
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    bond_types = {
        "single": Chem.BondType.SINGLE,
        "double": Chem.BondType.DOUBLE,
        "triple": Chem.BondType.TRIPLE,
    }
    try:
        with rdkit.rdBase.BlockLogs():
            periodic_table = Chem.GetPeriodicTable()
            writable = Chem.RWMol()
            for position, spec in enumerate(atoms):
                element, charge, isotope, explicit_hydrogens = spec
                if not isinstance(element, str) or not element:
                    raise StructureError(f"atom {position}: element must be a non-empty string")
                for name, value in (
                    ("formal charge", charge),
                    ("isotope", isotope),
                    ("explicit hydrogen count", explicit_hydrogens),
                ):
                    if isinstance(value, bool) or not isinstance(value, int):
                        raise StructureError(f"atom {position}: {name} must be an integer")
                if isotope < 0 or explicit_hydrogens < 0:
                    raise StructureError(
                        f"atom {position}: isotope and explicit hydrogen count must be >= 0"
                    )
                try:
                    periodic_table.GetAtomicNumber(element)
                except Exception as exc:
                    raise StructureError(
                        f"atom {position}: unknown element symbol {element!r}"
                    ) from exc
                atom = Chem.Atom(element)
                atom.SetFormalCharge(int(charge))
                atom.SetIsotope(int(isotope))
                atom.SetNumExplicitHs(int(explicit_hydrogens))
                atom.SetNoImplicit(True)
                writable.AddAtom(atom)

            seen_pairs: set[tuple[int, int]] = set()
            for position, spec in enumerate(bonds):
                index_1, index_2, order = spec
                count = writable.GetNumAtoms()
                if (
                    isinstance(index_1, bool)
                    or isinstance(index_2, bool)
                    or not isinstance(index_1, int)
                    or not isinstance(index_2, int)
                ):
                    raise StructureError(f"bond {position}: atom indices must be integers")
                if not 0 <= index_1 < count or not 0 <= index_2 < count:
                    raise StructureError(
                        f"bond {position}: atom indices ({index_1}, {index_2}) are outside "
                        f"0..{count - 1}"
                    )
                if index_1 == index_2:
                    raise StructureError(f"bond {position}: atom {index_1} is bonded to itself")
                if not isinstance(order, str) or order not in bond_types:
                    raise StructureError(
                        f"bond {position}: unknown bond order {order!r}; expected one of "
                        f"{sorted(bond_types)}"
                    )
                pair = (min(index_1, index_2), max(index_1, index_2))
                if pair in seen_pairs:
                    raise StructureError(
                        f"bond {position}: duplicate bond between atoms {index_1} and {index_2}"
                    )
                seen_pairs.add(pair)
                writable.AddBond(index_1, index_2, bond_types[order])

            molecule = writable.GetMol()
            Chem.SanitizeMol(molecule)
            return molecule
    except StructureError:
        raise
    except Exception as exc:
        raise StructureError(
            str(exc) or "RDKit could not build the molecule from the graph"
        ) from exc


def smiles_stereo_copy(molecule: Any) -> Any:
    """Return a copy with RDKit's graph stereochemistry assignment re-run on it.

    This is ``Chem.AssignStereochemistry(copy, cleanIt=True, force=True)`` on a copy: it
    sets the ``_CIPCode`` property of every specified stereocentre and the stereo label of
    every specified double bond from the graph, which is what a SMILES string declares.
    The independent PDBQT rebuild reads those labels as the stereochemistry the REMARK
    SMILES declares. The input molecule is never modified.
    """
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            copy = Chem.Mol(molecule)
            Chem.AssignStereochemistry(copy, cleanIt=True, force=True)
            return copy
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not assign graph stereochemistry") from exc


def stereo_from_3d_copy(molecule: Any) -> Any:
    """Return a copy with stereochemistry perceived from its single 3D conformer.

    This is ``Chem.AssignStereochemistryFrom3D(copy, replaceExistingTags=True)`` on a copy:
    chiral centres and double-bond stereo are re-perceived from the coordinates, replacing
    any carried tags, and the ``_CIPCode`` properties are set for the specified centres.
    The independent PDBQT rebuild reads those labels as the stereochemistry the PDBQT
    coordinates define and returns the copy as the rebuilt molecule. A molecule without
    exactly one conformer raises ``StructureError``. The input molecule is never modified.
    """
    try:
        import rdkit
        from rdkit import Chem
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            copy = Chem.Mol(molecule)
            if copy.GetNumConformers() != 1:
                raise StructureError("stereo perception from 3D requires exactly one conformer")
            Chem.AssignStereochemistryFrom3D(copy, replaceExistingTags=True)
            return copy
    except StructureError:
        raise
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not assign stereochemistry from 3D") from exc


def gasteiger_charges(molecule: Any) -> tuple[float, ...]:
    """Return RDKit Gasteiger partial charges, one per atom in atom order.

    This is ``rdPartialCharges.ComputeGasteigerCharges`` on a copy inside ``BlockLogs``: the
    input molecule is never modified. Values are returned raw, one per atom of ``molecule``
    in atom order; a non-finite value is returned as is and the caller decides what that
    means. A computation failure raises ``StructureError``; missing RDKit raises
    ``ChemUnavailable``. The seven-item cross-check uses this primitive to recompute the
    charge model of the prepared SDF molecule without Meeko.
    """
    try:
        import rdkit
        from rdkit import Chem
        from rdkit.Chem import rdPartialCharges
    except ImportError as exc:
        raise ChemUnavailable() from exc

    try:
        with rdkit.rdBase.BlockLogs():
            copy = Chem.Mol(molecule)
            rdPartialCharges.ComputeGasteigerCharges(copy)
            return tuple(float(atom.GetDoubleProp("_GasteigerCharge")) for atom in copy.GetAtoms())
    except Exception as exc:
        raise StructureError(str(exc) or "RDKit could not compute Gasteiger charges") from exc
