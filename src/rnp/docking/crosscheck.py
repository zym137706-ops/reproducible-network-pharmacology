"""Seven-item cross-check of one prepared ligand conformer (M3.3.5).

Scope: a pure library that compares the parties of one written ligand PDBQT — the source
structure recorded with the preparation, the prepared SDF molecule, the written PDBQT bytes, the
re-derived atom mapping and the molecule independently rebuilt from those bytes — under seven
named checks.  Each check keeps its own verdict, reason codes, differences and evidence; nothing
is collapsed into a single boolean.  The check names equal the booleans of the ``reconstruction``
object of the atom mapping record (``stereo_match`` is spelled ``stereochemistry_match`` here).
Nothing is written to disk, no command runs, Vina is not used and no G11 value is chosen.  A
passed report means the written PDBQT represents the prepared SDF molecule as far as these
checks see; it is not binding evidence and does not mean the ligand binds, is active or was
validated.  Record integration belongs to M3.3.6.

:func:`cross_check_ligand` binds its inputs first: it re-derives the atom mapping with
:func:`rnp.docking.mapping.build_atom_mapping` (the preparation record, the recorded SD bytes,
the written PDBQT bytes and the Meeko setup facts are checked there) and re-executes
:func:`rnp.docking.rebuild.rebuild_ligand_from_pdbqt` on the exact PDBQT bytes.  The report
therefore records the evidence of the comparisons, not a binding certificate: verifying it again
needs the recorded bytes and a fresh call.  :func:`cross_check_record_problems` checks a report
against ``schemas/dock_cross_check.schema.json`` and against its own arithmetic and verdict rules
without the bytes.

The seven checks (schema 1.0, unreleased):

* ``heavy_atom_graph_match`` — the heavy-atom bond graphs of the source (registered structures
  only), the SDF molecule and the rebuilt molecule (mapped to SDF atoms through the atom
  mapping), the agreement of the mapping rows with the SDF elements and the PDBQT atom types,
  and every torsion-tree branch edge being a bond of the SDF molecule.
* ``bond_orders_match`` — every SDF bond whose two atoms are PDBQT atoms (heavy or retained
  hydrogen) against the bond table of the rebuilt molecule, after sanitization.
* ``aromaticity_match`` — aromatic atoms and bonds of the SDF and rebuilt molecules and the AD4
  type ``A`` atoms against the SDF aromatic carbon atoms.
* ``formal_charges_match`` — formal charges per atom and in total across the source, the
  preparation record, the SDF molecule and the rebuilt molecule; the source is compared with
  the SDF only when the record does not declare a net charge change.
* ``partial_charges_valid`` — a written PDBQT partial charge is valid when it equals the charge
  model recomputed on the SDF molecule (toolkit Gasteiger for the protocol's ``gasteiger``
  model, zeros for ``zero``) within half a unit of the last written decimal (0.0005 plus
  floating-point noise), a PDBQT atom's expected charge being the sum over its own SDF atom and
  its merged hydrogens.  Meeko removes or retypes Mg, Ca, Mn, Fe, Zn and Se before Gasteiger
  charging, so a molecule with one of those elements has no independently recomputable model and
  the check is not evaluable.
* ``stereochemistry_match`` — stereo labels perceived from the SDF coordinates, perceived from
  the PDBQT coordinates (the rebuilt molecule) and declared by the REMARK SMILES, all in SDF atom
  space, and for a registered structure the labels the source SMILES declares; undeclared SDF
  stereo atoms are recorded, never a failure.
* ``atom_counts_match`` — atom counts as every party reports or derives them, one identity line
  per counted quantity, and the hydrogens of every PDBQT atom as the mapping rows and the
  rebuild count them.

Beside the seven checks ``coordinates`` compares every written PDBQT coordinate with the SDF
coordinate of the atom it maps onto against the protocol's
``tolerances.prepared_coordinate_angstrom``.

Verdicts: ``passed`` when every comparison a check makes agrees; ``failed`` when any evaluated
comparison disagrees, or when the independent rebuild failed because the PDBQT contradicts itself
or its structure records are unreadable; ``not_evaluable`` when a party a check needs is missing
(a rebuild whose REMARK records are insufficient, a charge model that cannot be recomputed) and
nothing evaluated disagrees.  The overall status is ``passed`` only when all seven checks and the
coordinate comparison pass, ``failed`` when any of them fails, otherwise ``not_evaluable``.
Reason codes are the vocabulary of ``dock_atom_mapping.schema.json``; within one check a code
names the class of the failed comparison and the differences say which parties disagree.
"""

from __future__ import annotations

import copy
import hashlib
import math
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from ..config import validate_document
from ..errors import ConfigError, InputError
from ..strict_json import number_problems
from ..structures import chem
from . import _crosscheck_charge, _crosscheck_counts, _crosscheck_graph
from ._numbers import oversized_numbers
from .mapping import AtomMapping, build_atom_mapping
from .protocol import validate_protocol
from .rebuild import (
    REBUILD_REASON_CODES,
    REBUILD_STATUSES,
    LigandRebuild,
    rebuild_ligand_from_pdbqt,
    rebuild_record_problems,
)

SCHEMA_NAME = "dock_cross_check"

CHECK_NAMES = (
    "heavy_atom_graph_match",
    "bond_orders_match",
    "aromaticity_match",
    "formal_charges_match",
    "partial_charges_valid",
    "stereochemistry_match",
    "atom_counts_match",
)
CHECK_VERDICTS = ("passed", "failed", "not_evaluable")
STATUS_PASSED, STATUS_FAILED, STATUS_NOT_EVALUABLE = CHECK_VERDICTS

REASON_AROMATICITY_CONFLICT = "aromaticity_conflict"
REASON_COORDINATE_MISMATCH = "coordinate_mismatch"
REASON_HEAVY_ATOM_COUNT_MISMATCH = "heavy_atom_count_mismatch"
REASON_MISSING_REMARK = "missing_pdbqt_remark"
REASON_PARTIAL_CHARGE_INVALID = "partial_charge_invalid"
REASON_RECONSTRUCTION_MISMATCH = "pdbqt_reconstruction_mismatch"
REASON_STEREO_CONFLICT = "stereo_conflict"

#: Enum order of ``schemas/dock_atom_mapping.schema.json``; every reason code list is sorted in
#: this order and no other code is ever written.
_REASON_ORDER = (
    "aromaticity_conflict",
    "coordinate_mismatch",
    "heavy_atom_count_mismatch",
    "mapping_incomplete",
    "missing_pdbqt_remark",
    "multiple_molecule_setups",
    "output_missing",
    "partial_charge_invalid",
    "pdbqt_reconstruction_mismatch",
    "preparation_failed",
    "stereo_conflict",
    "unsupported_pseudoatom",
)

#: Parties each check compares, in the order the report lists them (schema ``parties`` const).
_CHECK_PARTIES = {
    "heavy_atom_graph_match": ("source", "sdf", "mapping", "pdbqt", "rebuilt"),
    "bond_orders_match": ("sdf", "mapping", "rebuilt"),
    "aromaticity_match": ("sdf", "mapping", "pdbqt", "rebuilt"),
    "formal_charges_match": ("source", "record", "sdf", "mapping", "rebuilt"),
    "partial_charges_valid": ("protocol", "sdf", "mapping", "pdbqt"),
    "stereochemistry_match": ("source", "record", "sdf", "mapping", "pdbqt", "rebuilt"),
    "atom_counts_match": ("source", "record", "sdf", "mapping", "pdbqt", "rebuilt"),
}

#: The counted identities of ``atom_counts_match``, in report order.
IDENTITY_NAMES = (
    "sdf_atoms",
    "heavy_atoms",
    "sdf_hydrogens",
    "source_hydrogens",
    "pdbqt_atoms",
    "pdbqt_polar_hydrogens",
    "pdbqt_nonpolar_hydrogens",
    "pdbqt_retained_hydrogens",
    "merged_hydrogens",
    "hydrogen_accounting",
)
_IDENTITY_PARTIES = {
    "sdf_atoms": ("sdf", "mapping"),
    "heavy_atoms": ("source", "sdf", "mapping", "pdbqt", "rebuilt"),
    "sdf_hydrogens": ("record", "sdf"),
    "source_hydrogens": ("source", "record", "sdf"),
    "pdbqt_atoms": ("mapping", "pdbqt", "rebuilt"),
    "pdbqt_polar_hydrogens": ("mapping", "pdbqt", "rebuilt"),
    "pdbqt_nonpolar_hydrogens": ("mapping", "pdbqt", "rebuilt"),
    "pdbqt_retained_hydrogens": ("mapping", "pdbqt", "rebuilt"),
    "merged_hydrogens": ("mapping", "rebuilt"),
    "hydrogen_accounting": ("sdf", "mapping", "rebuilt"),
}

_ROLES = (
    "heavy",
    "retained_polar_hydrogen",
    "retained_nonpolar_hydrogen",
    "merged_polar_hydrogen",
    "merged_nonpolar_hydrogen",
)
_MERGED_ROLES = ("merged_polar_hydrogen", "merged_nonpolar_hydrogen")
_POLAR_HYDROGEN_TYPES = ("HD", "HS")
_BOND_TYPES = ("single", "double", "triple", "aromatic")
_SDF_BOND_TYPES = {"SINGLE": "single", "DOUBLE": "double", "TRIPLE": "triple"}
#: Elements Meeko removes or retypes before Gasteiger charging (0.9.0 utils.rdkitutils).
_GASTEIGER_SPECIAL_ELEMENTS = frozenset({"Mg", "Ca", "Mn", "Fe", "Zn", "Se"})
#: The PDBQT charge column writes three decimals; a charge computed by the model rounds to the
#: nearest such value, so it differs from the written value by at most half a unit of the last
#: decimal plus floating-point noise.
_WRITTEN_CHARGE_HALF_UNIT = 0.0005
_FLOAT_NOISE = 1e-9
_DEVIATION_BOUND = _WRITTEN_CHARGE_HALF_UNIT + _FLOAT_NOISE
#: Report leaves that hold JSON numbers (everything else is an integer, boolean or string).
_REAL_FIELDS = frozenset(
    {
        "min_charge",
        "max_charge",
        "sum_charge",
        "net_deviation_from_formal_charge",
        "model_sum",
        "max_abs_deviation",
        "deviation_bound",
        "written",
        "expected",
        "max_deviation_angstrom",
        "declared_coordinate_tolerance_angstrom",
    }
)
_SHA256_TEXT = re.compile(r"[0-9a-f]{64}\Z")


@dataclass(frozen=True)
class CrossCheck:
    """The seven-item cross-check of one prepared ligand conformer (M3.3.5).

    ``record`` is the schema-valid report of ``schemas/dock_cross_check.schema.json``;
    ``mapping`` is the atom mapping re-derived by :func:`cross_check_ligand`; ``rebuild`` is the
    independent rebuild of the same PDBQT bytes; ``notes`` equals ``record["notes"]``.
    ``reconstruction()`` returns the nine-key comparison the atom mapping record's
    ``record_with`` takes.
    """

    record: dict[str, Any]
    mapping: AtomMapping
    rebuild: LigandRebuild
    notes: tuple[str, ...]

    def reconstruction(self) -> dict[str, Any]:
        """Return the reconstruction comparison derived from the seven checks and the coordinates.

        Keys equal the ``reconstruction`` object of ``dock_atom_mapping.schema.json``: each
        boolean is true exactly when the corresponding check verdict is ``passed`` (and false for
        ``failed`` or ``not_evaluable``: an unevaluated check is never reported as a match);
        ``max_coordinate_deviation_angstrom`` and
        ``declared_coordinate_tolerance_angstrom`` are the coordinate comparison's values (null
        deviation when it could not be evaluated, which ``record_with`` refuses).
        """
        checks = self.record["checks"]
        coordinates = self.record["coordinates"]
        return {
            "heavy_atom_graph_match": checks["heavy_atom_graph_match"]["verdict"] == "passed",
            "bond_orders_match": checks["bond_orders_match"]["verdict"] == "passed",
            "aromaticity_match": checks["aromaticity_match"]["verdict"] == "passed",
            "formal_charges_match": checks["formal_charges_match"]["verdict"] == "passed",
            "partial_charges_valid": checks["partial_charges_valid"]["verdict"] == "passed",
            "stereo_match": checks["stereochemistry_match"]["verdict"] == "passed",
            "atom_counts_match": checks["atom_counts_match"]["verdict"] == "passed",
            "max_coordinate_deviation_angstrom": coordinates["max_deviation_angstrom"],
            "declared_coordinate_tolerance_angstrom": coordinates[
                "declared_coordinate_tolerance_angstrom"
            ],
        }


# --- small helpers -----------------------------------------------------------------------------
def _is_sequence(value: Any) -> bool:
    return not isinstance(value, (str, bytes, bytearray)) and isinstance(value, Sequence)


def _ordered_codes(codes: Any) -> list[str]:
    """Return ``codes`` sorted in the atom-mapping enum order without duplicates."""
    present = {str(code) for code in codes}
    unknown = sorted(present - set(_REASON_ORDER))
    if unknown:
        raise RuntimeError(f"internal error: unknown reason code(s) {unknown!r}")
    return [code for code in _REASON_ORDER if code in present]


def _rebuild_codes(reason_codes: Sequence[str]) -> list[str]:
    present = {str(code) for code in reason_codes}
    unknown = sorted(present - set(REBUILD_REASON_CODES))
    if unknown:
        raise InputError(
            "rebuild.reason_codes: unknown reason code(s)",
            details=[f"rebuild.reason_codes: {unknown!r} is not a rebuild reason code"],
        )
    return [code for code in REBUILD_REASON_CODES if code in present]


def _round3(value: float) -> float:
    """Round to three decimals, never ``-0.0``."""
    rounded = round(float(value), 3)
    if rounded == 0.0:
        return 0.0
    return rounded


def _stereo_labels(molecule: Any) -> tuple[dict[int, str], dict[tuple[int, int], str]]:
    """Read the ``_CIPCode`` atom labels and the non-``STEREONONE`` bond stereo labels."""
    atom_labels: dict[int, str] = {}
    for atom in molecule.GetAtoms():
        if atom.HasProp("_CIPCode"):
            atom_labels[int(atom.GetIdx())] = str(atom.GetProp("_CIPCode"))
    bond_labels: dict[tuple[int, int], str] = {}
    for bond in molecule.GetBonds():
        stereo = str(bond.GetStereo())
        if stereo != "STEREONONE":
            first, second = sorted((int(bond.GetBeginAtomIdx()), int(bond.GetEndAtomIdx())))
            bond_labels[(first, second)] = stereo
    return atom_labels, bond_labels


def _sdf_bond_type(bond: Any, first: int, second: int) -> str:
    if bond.GetIsAromatic():
        return "aromatic"
    kind = str(bond.GetBondType())
    if kind not in _SDF_BOND_TYPES:
        raise InputError(
            "the SDF molecule has a bond type outside single/double/triple/aromatic",
            details=[f"ligand_sdf: bond ({first}, {second}) has orientation type {kind!r}"],
        )
    return _SDF_BOND_TYPES[kind]


def _bond_type_counts(values: Any) -> dict[str, int]:
    counts = {name: 0 for name in _BOND_TYPES}
    for value in values:
        if value not in counts:
            raise InputError(
                "the rebuild report molecule has an unknown bond type",
                details=[f"rebuild.record.molecule.bonds: {value!r}"],
            )
        counts[value] += 1
    return counts


def _graph_differences(
    label: str,
    left_pairs: Sequence[Sequence[int]],
    left_name: str,
    right_pairs: Sequence[Sequence[int]],
    right_name: str,
) -> list[str]:
    left_set = {tuple(pair) for pair in left_pairs}
    right_set = {tuple(pair) for pair in right_pairs}
    differences = []
    for pair in sorted(left_set - right_set):
        differences.append(
            f"{label}: {right_name} lacks heavy bond {list(pair)} present in {left_name}"
        )
    for pair in sorted(right_set - left_set):
        differences.append(
            f"{label}: {left_name} lacks heavy bond {list(pair)} present in {right_name}"
        )
    return differences


def _identity(name: str, parties: Sequence[tuple[str, int | None]]) -> dict[str, Any]:
    values = [value for _, value in parties]
    if any(value is None for value in values):
        equal: bool | None = None
    else:
        equal = len(set(values)) <= 1
    return {
        "name": name,
        "parties": [{"party": party, "value": value} for party, value in parties],
        "equal": equal,
    }


def _check_record(
    name: str,
    verdict: str,
    codes: Sequence[str],
    differences: Sequence[str],
    evidence: dict[str, Any],
) -> dict[str, Any]:
    return {
        "verdict": verdict,
        "parties": list(_CHECK_PARTIES[name]),
        "reason_codes": list(codes),
        "differences": list(differences),
        "evidence": evidence,
    }


# --- the parties of one cross-check ------------------------------------------------------------
class _Parties:
    """Facts extracted from every party of one cross-check, and the seven comparisons."""

    def __init__(
        self,
        protocol: Mapping[str, Any],
        record: Mapping[str, Any],
        sdf_bytes: bytes,
        mapping: Any,
        rebuild: Any,
    ) -> None:
        self.protocol = protocol
        self.record = record
        self.charge_model = protocol["preparation"]["meeko"]["charge_model"]
        self.tolerance = protocol["tolerances"]["prepared_coordinate_angstrom"]

        ligand_source = record.get("ligand_source")
        if not isinstance(ligand_source, Mapping) or ligand_source.get("kind") not in (
            "registered_structure",
            "frozen_control",
        ):
            raise InputError(
                "ligand_preparation.record.ligand_source: expected a registered structure or "
                "frozen control ligand source",
                details=[
                    "ligand_preparation.record.ligand_source: "
                    f"{ligand_source!r}"
                ],
            )
        self.registered = ligand_source.get("kind") == "registered_structure"

        try:
            sdf_mol = chem.molecule_from_sdf(sdf_bytes)
        except chem.StructureError as exc:
            raise InputError(
                "the recorded SD-file bytes cannot be read back as a molecule",
                details=[f"ligand_sdf: the toolkit failed: {exc}"],
            ) from exc
        if sdf_mol.GetNumConformers() != 1:
            raise InputError(
                "the SDF molecule must carry exactly one conformer",
                details=[
                    f"ligand_sdf: {sdf_mol.GetNumConformers()} conformer(s)"
                ],
            )
        try:
            stereo_mol = chem.stereo_from_3d_copy(sdf_mol)
        except chem.StructureError as exc:
            raise InputError(
                "the stereochemistry of the SDF molecule cannot be perceived",
                details=[f"ligand_sdf: the toolkit failed: {exc}"],
            ) from exc

        self.sdf_mol = sdf_mol
        self.n_sdf = int(sdf_mol.GetNumAtoms())
        self.symbols = [str(sdf_mol.GetAtomWithIdx(i).GetSymbol()) for i in range(self.n_sdf)]
        self.sdf_charges = [
            int(sdf_mol.GetAtomWithIdx(i).GetFormalCharge()) for i in range(self.n_sdf)
        ]
        self.sdf_net_charge = sum(self.sdf_charges)
        self.sdf_charged = sorted(
            [index, charge] for index, charge in enumerate(self.sdf_charges) if charge != 0
        )
        self.sdf_heavy = {
            i for i in range(self.n_sdf) if sdf_mol.GetAtomWithIdx(i).GetAtomicNum() > 1
        }
        self.sdf_hydrogens = set(range(self.n_sdf)) - self.sdf_heavy
        self.sdf_bonds: dict[tuple[int, int], str] = {}
        for bond in sdf_mol.GetBonds():
            first, second = sorted(
                (int(bond.GetBeginAtomIdx()), int(bond.GetEndAtomIdx()))
            )
            self.sdf_bonds[(first, second)] = _sdf_bond_type(bond, first, second)
        self.sdf_heavy_bonds = sorted(
            [a, b] for (a, b) in self.sdf_bonds if a in self.sdf_heavy and b in self.sdf_heavy
        )
        self.aromatic_atoms = sorted(
            i for i in range(self.n_sdf) if sdf_mol.GetAtomWithIdx(i).GetIsAromatic()
        )
        self.aromatic_bonds = sorted(
            [a, b] for (a, b), kind in self.sdf_bonds.items() if kind == "aromatic"
        )
        self.aromatic_carbons = sorted(
            i for i in self.aromatic_atoms if self.symbols[i] == "C"
        )
        atom_labels, bond_labels = _stereo_labels(stereo_mol)
        self.sdf_perceived_atoms = sorted(
            [index, label] for index, label in atom_labels.items()
        )
        self.sdf_perceived_bonds = sorted(
            [first, second, label] for (first, second), label in bond_labels.items()
        )

        self._load_mapping(mapping)
        self._load_source()
        self._load_rebuild(rebuild)

    # ... mapping ...
    def _load_mapping(self, mapping: Any) -> None:
        rows = getattr(mapping, "mapping", None)
        reverse = getattr(mapping, "reverse", None)
        counts = getattr(mapping, "counts", None)
        files = getattr(mapping, "files", None)
        if (
            not _is_sequence(rows)
            or not _is_sequence(reverse)
            or not isinstance(counts, Mapping)
            or not isinstance(files, Mapping)
        ):
            raise InputError(
                "mapping: expected the AtomMapping returned by build_atom_mapping",
                details=["mapping: expected mapping, reverse, counts and files"],
            )
        for key in ("ligand_sdf", "ligand_pdbqt"):
            if not isinstance(files.get(key), Mapping):
                raise InputError(
                    "mapping.files: expected ligand_sdf and ligand_pdbqt file references",
                    details=[f"mapping.files.{key}: missing"],
                )
        self.mapping_files = files
        self.rows = [dict(row) for row in rows]
        for index, row in enumerate(self.rows):
            if row.get("sdf_atom_index") != index:
                raise InputError(
                    "mapping.mapping: rows must be in SDF order with sdf_atom_index equal to "
                    "the row position",
                    details=[
                        f"mapping.mapping[{index}].sdf_atom_index: {row.get('sdf_atom_index')!r}"
                    ],
                )
            if row.get("role") not in _ROLES:
                raise InputError(
                    "mapping.mapping: unknown row role",
                    details=[f"mapping.mapping[{index}].role: {row.get('role')!r}"],
                )
        for key in (
            "source_heavy_atoms",
            "sdf_atoms",
            "sdf_heavy_atoms",
            "pdbqt_atoms",
            "pdbqt_heavy_atoms",
            "pdbqt_polar_hydrogens",
            "pdbqt_nonpolar_hydrogens",
            "merged_hydrogens",
        ):
            value = counts.get(key)
            if type(value) is not int or value < 0:
                raise InputError(
                    "mapping.counts: expected a non-negative integer per count",
                    details=[f"mapping.counts.{key}: {value!r}"],
                )
        self.counts = dict(counts)
        self.n = int(self.counts["pdbqt_atoms"])
        self.sdf_of_pdbqt: dict[int, int] = {}
        self.merged_of_pdbqt: dict[int, tuple[int, ...]] = {}
        for entry in reverse:
            if not isinstance(entry, Mapping):
                raise InputError(
                    "mapping.pdbqt_to_sdf: expected one mapping per PDBQT atom",
                    details=[f"mapping.pdbqt_to_sdf: got {type(entry).__name__}"],
                )
            index = entry.get("pdbqt_atom_index")
            sdf_index = entry.get("sdf_atom_index")
            merged = entry.get("merged_hydrogen_sdf_indices")
            if type(index) is not int or not 0 <= index < self.n:
                raise InputError(
                    "mapping.pdbqt_to_sdf: PDBQT atom index outside 0..n-1",
                    details=[f"mapping.pdbqt_to_sdf: pdbqt_atom_index {index!r}"],
                )
            if index in self.sdf_of_pdbqt:
                raise InputError(
                    "mapping.pdbqt_to_sdf: duplicate PDBQT atom index",
                    details=[f"mapping.pdbqt_to_sdf: pdbqt atom {index} appears twice"],
                )
            if type(sdf_index) is not int or not 0 <= sdf_index < len(self.rows):
                raise InputError(
                    "mapping.pdbqt_to_sdf: SDF atom index outside the mapping rows",
                    details=[f"mapping.pdbqt_to_sdf[{index}].sdf_atom_index: {sdf_index!r}"],
                )
            if not _is_sequence(merged) or any(type(item) is not int for item in merged):
                raise InputError(
                    "mapping.pdbqt_to_sdf: merged_hydrogen_sdf_indices must be integers",
                    details=[
                        f"mapping.pdbqt_to_sdf[{index}].merged_hydrogen_sdf_indices: "
                        f"{merged!r}"
                    ],
                )
            self.sdf_of_pdbqt[index] = sdf_index
            self.merged_of_pdbqt[index] = tuple(int(item) for item in merged)
        if sorted(self.sdf_of_pdbqt) != list(range(self.n)):
            raise InputError(
                "mapping.pdbqt_to_sdf: expected one entry for every PDBQT atom 0..n-1",
                details=[
                    f"mapping.pdbqt_to_sdf: covers {sorted(self.sdf_of_pdbqt)} "
                    f"of 0..{self.n - 1}"
                ],
            )
        self.retained_row_by_pdbqt: dict[int, dict[str, Any]] = {}
        for row in self.rows:
            if row["role"] in _MERGED_ROLES:
                continue
            index = row.get("pdbqt_atom_index")
            if type(index) is not int or not 0 <= index < self.n:
                raise InputError(
                    "mapping.mapping: retained rows must name a PDBQT atom in 0..n-1",
                    details=[
                        f"mapping.mapping[{row['sdf_atom_index']}].pdbqt_atom_index: "
                        f"{index!r}"
                    ],
                )
            if index in self.retained_row_by_pdbqt:
                raise InputError(
                    "mapping.mapping: two retained rows name the same PDBQT atom",
                    details=[f"mapping.mapping: pdbqt atom {index} appears twice"],
                )
            self.retained_row_by_pdbqt[index] = row
        if sorted(self.retained_row_by_pdbqt) != list(range(self.n)):
            raise InputError(
                "mapping.mapping: retained rows do not cover every PDBQT atom",
                details=[
                    f"mapping.mapping: retained PDBQT atoms {sorted(self.retained_row_by_pdbqt)} "
                    f"of 0..{self.n - 1}"
                ],
            )
        self.sdf_has_pdbqt_atom = {
            row["sdf_atom_index"] for row in self.rows if row["role"] not in _MERGED_ROLES
        }
        heavy_rows = sum(1 for row in self.rows if row["role"] == "heavy")
        expected_counts = {
            "source_heavy_atoms": heavy_rows,
            "sdf_atoms": len(self.rows),
            "sdf_heavy_atoms": heavy_rows,
            "pdbqt_atoms": self.n,
            "pdbqt_heavy_atoms": heavy_rows,
            "pdbqt_polar_hydrogens": sum(
                1 for row in self.rows if row["role"] == "retained_polar_hydrogen"
            ),
            "pdbqt_nonpolar_hydrogens": sum(
                1 for row in self.rows if row["role"] == "retained_nonpolar_hydrogen"
            ),
            "merged_hydrogens": sum(
                1 for row in self.rows if row["role"] in _MERGED_ROLES
            ),
        }
        for key, expected in expected_counts.items():
            if self.counts[key] != expected:
                raise InputError(
                    "mapping.counts: the counts disagree with the mapping rows",
                    details=[
                        f"mapping.counts.{key}: {self.counts[key]} vs {expected} from the rows"
                    ],
                )

    # ... source ...
    def _load_source(self) -> None:
        self.source: dict[str, Any] | None = None
        self.source_heavy: list[int] = []
        self.source_heavy_bonds: list[list[int]] = []
        self.source_symbols: dict[int, str] = {}
        self.source_to_sdf: dict[int, int] = {}
        if not self.registered:
            return
        source_structure = self.record.get("source_structure")
        smiles = (
            source_structure.get("smiles") if isinstance(source_structure, Mapping) else None
        )
        if not isinstance(smiles, str) or not smiles:
            raise InputError(
                "the ligand preparation record carries no registered state SMILES",
                details=[
                    "ligand_preparation.record.source_structure.smiles: must be the registered "
                    "state SMILES"
                ],
            )
        selected = self.record.get("selected_fragment_index")
        try:
            full = chem.molecule_from_smiles_with_hydrogens(smiles)
            heavy_positions, explicit = chem.source_atom_positions(smiles, selected)
            stereo_atoms, stereo_bonds = _stereo_labels(chem.smiles_stereo_copy(full))
        except chem.StructureError as exc:
            raise InputError(
                "the registered state SMILES cannot be parsed for the cross-check",
                details=[
                    f"ligand_preparation.record.source_structure.smiles: {smiles!r}: {exc}"
                ],
            ) from exc
        source_positions = set(heavy_positions) | {
            position for positions in explicit.values() for position in positions
        }
        heavy_set = set(heavy_positions)
        heavy_bonds: list[list[int]] = []
        for bond in full.GetBonds():
            first = int(bond.GetBeginAtomIdx())
            second = int(bond.GetEndAtomIdx())
            if first in heavy_set and second in heavy_set:
                heavy_bonds.append([min(first, second), max(first, second)])
        heavy_bonds.sort()
        declared_atoms = sorted(
            [position, label]
            for position, label in stereo_atoms.items()
            if position in source_positions
        )
        declared_bonds = sorted(
            [min(first, second), max(first, second), label]
            for (first, second), label in stereo_bonds.items()
            if first in source_positions and second in source_positions
        )
        charges = {
            position: int(full.GetAtomWithIdx(position).GetFormalCharge())
            for position in source_positions
        }
        self.source = {
            "net_charge": sum(charges.values()),
            "charged": sorted(
                [position, charge] for position, charge in charges.items() if charge != 0
            ),
            "stereo_atoms": declared_atoms,
            "stereo_bonds": declared_bonds,
        }
        self.source_heavy = sorted(int(position) for position in heavy_positions)
        self.source_heavy_bonds = heavy_bonds
        self.source_symbols = {
            position: str(full.GetAtomWithIdx(position).GetSymbol())
            for position in source_positions
        }
        self.source_to_sdf = {
            row["source_atom_index"]: row["sdf_atom_index"]
            for row in self.rows
            if row.get("source_atom_index") is not None
        }

    # ... rebuild ...
    def _load_rebuild(self, rebuild: Any) -> None:
        status = getattr(rebuild, "status", None)
        if status not in REBUILD_STATUSES:
            raise InputError(
                "rebuild: expected the LigandRebuild returned by rebuild_ligand_from_pdbqt",
                details=[f"rebuild.status: {status!r}"],
            )
        report = getattr(rebuild, "record", None)
        if not isinstance(report, Mapping):
            raise InputError(
                "rebuild.record: expected the rebuild report mapping",
                details=[f"rebuild.record: got {type(report).__name__}"],
            )
        raw_codes = getattr(rebuild, "reason_codes", None)
        if not _is_sequence(raw_codes):
            raise InputError(
                "rebuild.reason_codes: expected a sequence of reason codes",
                details=[f"rebuild.reason_codes: got {type(raw_codes).__name__}"],
            )
        sha = report.get("pdbqt_sha256")
        if not isinstance(sha, str) or _SHA256_TEXT.fullmatch(sha) is None:
            raise InputError(
                "rebuild.record.pdbqt_sha256: expected a SHA-256 hex digest",
                details=[f"rebuild.record.pdbqt_sha256: {sha!r}"],
            )
        version = report.get("toolkit_version")
        if not isinstance(version, str) or not version:
            raise InputError(
                "rebuild.record.toolkit_version: expected the toolkit version text",
                details=[f"rebuild.record.toolkit_version: {version!r}"],
            )
        self.rebuild = rebuild
        self.rebuild_record = report
        self.rebuild_status = status
        self.rebuild_codes = _rebuild_codes(raw_codes)
        self.structure = report.get("structure")
        self.molecule = report.get("molecule")
        self.structure_present = self.structure is not None
        self.molecule_present = self.molecule is not None
        if (status == "rebuilt") != self.molecule_present:
            raise InputError(
                "rebuild: the status and the molecule record disagree",
                details=[
                    f"rebuild.status: {status!r} with molecule "
                    f"{'present' if self.molecule_present else 'absent'}"
                ],
            )
        if self.molecule_present and not self.structure_present:
            raise InputError(
                "rebuild: a rebuilt molecule requires its structure records",
                details=["rebuild.record.structure: null with a molecule present"],
            )
        self.structure_atoms: list[dict[str, Any]] = []
        if self.structure_present:
            if not isinstance(self.structure, Mapping):
                raise InputError(
                    "rebuild.record.structure: expected the structure object",
                    details=[f"rebuild.record.structure: got {type(self.structure).__name__}"],
                )
            atoms = self.structure.get("atoms")
            if not _is_sequence(atoms) or len(atoms) != self.n:
                raise InputError(
                    "rebuild.record.structure: atoms must list every PDBQT atom of the mapping",
                    details=[
                        "rebuild.record.structure.atoms: "
                        f"{len(atoms) if _is_sequence(atoms) else atoms!r} "
                        f"atom(s) for {self.n} PDBQT atom(s)"
                    ],
                )
            for index, row in enumerate(atoms):
                if not isinstance(row, Mapping) or row.get("pdbqt_atom_index") != index:
                    raise InputError(
                        "rebuild.record.structure: atoms must be in PDBQT order",
                        details=[
                            f"rebuild.record.structure.atoms[{index}].pdbqt_atom_index: "
                            f"{row.get('pdbqt_atom_index') if isinstance(row, Mapping) else row!r}"
                        ],
                    )
                atom_type = row.get("ad4_atom_type")
                if not isinstance(atom_type, str) or not atom_type:
                    raise InputError(
                        "rebuild.record.structure.atoms: expected an ad4_atom_type",
                        details=[
                            f"rebuild.record.structure.atoms[{index}].ad4_atom_type: "
                            f"{atom_type!r}"
                        ],
                    )
                for key in ("x", "y", "z", "partial_charge"):
                    value = row.get(key)
                    if (
                        isinstance(value, bool)
                        or not isinstance(value, (int, float))
                        or not math.isfinite(float(value))
                    ):
                        raise InputError(
                            "rebuild.record.structure.atoms: expected a finite number",
                            details=[
                                f"rebuild.record.structure.atoms[{index}].{key}: {value!r}"
                            ],
                        )
            self.structure_atoms = [dict(row) for row in atoms]
            tree = self.structure.get("torsion_tree")
            if not isinstance(tree, Mapping) or not _is_sequence(tree.get("branches")):
                raise InputError(
                    "rebuild.record.structure.torsion_tree: expected the torsion tree",
                    details=["rebuild.record.structure.torsion_tree: missing branches"],
                )
            for position, branch in enumerate(tree["branches"]):
                if (
                    not isinstance(branch, Mapping)
                    or type(branch.get("parent")) is not int
                    or type(branch.get("first")) is not int
                    or not 0 <= branch["parent"] < self.n
                    or not 0 <= branch["first"] < self.n
                ):
                    raise InputError(
                        "rebuild.record.structure.torsion_tree.branches: expected parent and "
                        "first atoms in 0..n-1",
                        details=[
                            "rebuild.record.structure.torsion_tree.branches"
                            f"[{position}]: {branch!r}"
                        ],
                    )
        self.molecule_atoms: list[dict[str, Any]] = []
        if self.molecule_present:
            if not isinstance(self.molecule, Mapping):
                raise InputError(
                    "rebuild.record.molecule: expected the molecule object",
                    details=[f"rebuild.record.molecule: got {type(self.molecule).__name__}"],
                )
            atoms = self.molecule.get("atoms")
            if not _is_sequence(atoms) or len(atoms) != self.n:
                raise InputError(
                    "rebuild.record.molecule: atoms must list every PDBQT atom of the mapping",
                    details=[
                        f"rebuild.record.molecule.atoms: "
                        f"{len(atoms) if _is_sequence(atoms) else atoms!r} atom(s) for "
                        f"{self.n} PDBQT atom(s)"
                    ],
                )
            for index, row in enumerate(atoms):
                if not isinstance(row, Mapping) or row.get("pdbqt_atom_index") != index:
                    raise InputError(
                        "rebuild.record.molecule: atoms must be in PDBQT order",
                        details=[
                            f"rebuild.record.molecule.atoms[{index}].pdbqt_atom_index: "
                            f"{row.get('pdbqt_atom_index') if isinstance(row, Mapping) else row!r}"
                        ],
                    )
                if not isinstance(row.get("element"), str) or not row["element"]:
                    raise InputError(
                        "rebuild.record.molecule.atoms: expected an element",
                        details=[
                            f"rebuild.record.molecule.atoms[{index}].element: "
                            f"{row.get('element')!r}"
                        ],
                    )
                for key in ("formal_charge", "retained_hydrogens", "merged_hydrogens"):
                    if type(row.get(key)) is not int:
                        raise InputError(
                            "rebuild.record.molecule.atoms: expected an integer",
                            details=[
                                f"rebuild.record.molecule.atoms[{index}].{key}: "
                                f"{row.get(key)!r}"
                            ],
                        )
                if not isinstance(row.get("aromatic"), bool):
                    raise InputError(
                        "rebuild.record.molecule.atoms: expected a boolean aromatic flag",
                        details=[
                            f"rebuild.record.molecule.atoms[{index}].aromatic: "
                            f"{row.get('aromatic')!r}"
                        ],
                    )
            self.molecule_atoms = [dict(row) for row in atoms]
            for key in (
                "atom_count",
                "heavy_atoms",
                "hydrogen_atoms",
                "retained_polar_hydrogens",
                "retained_nonpolar_hydrogens",
                "merged_hydrogens",
                "formal_charge",
            ):
                if type(self.molecule.get(key)) is not int:
                    raise InputError(
                        "rebuild.record.molecule: expected an integer count",
                        details=[f"rebuild.record.molecule.{key}: {self.molecule.get(key)!r}"],
                    )
            bonds = self.molecule.get("bonds")
            if not _is_sequence(bonds):
                raise InputError(
                    "rebuild.record.molecule.bonds: expected the bond list",
                    details=[f"rebuild.record.molecule.bonds: {type(bonds).__name__}"],
                )
            for position, bond in enumerate(bonds):
                if (
                    not isinstance(bond, Mapping)
                    or type(bond.get("atom_1")) is not int
                    or type(bond.get("atom_2")) is not int
                    or not 0 <= bond["atom_1"] < self.n
                    or not 0 <= bond["atom_2"] < self.n
                    or not isinstance(bond.get("bond_type"), str)
                ):
                    raise InputError(
                        "rebuild.record.molecule.bonds: expected atom_1, atom_2 in 0..n-1 and "
                        "a bond_type",
                        details=[f"rebuild.record.molecule.bonds[{position}]: {bond!r}"],
                    )
            elements = self.molecule.get("stereo_elements")
            if not _is_sequence(elements):
                raise InputError(
                    "rebuild.record.molecule.stereo_elements: expected the stereo element list",
                    details=[
                        "rebuild.record.molecule.stereo_elements: "
                        f"{type(elements).__name__}"
                    ],
                )

    # ... verdict helper ...
    def _finish_molecule_check(
        self,
        differences: Sequence[str],
        own_codes: Sequence[str],
        rebuild_failed_own: Sequence[str] | None = None,
    ) -> tuple[str, list[str], list[str]]:
        ordered = sorted(set(differences))
        failed_own = tuple(own_codes if rebuild_failed_own is None else rebuild_failed_own)
        if self.rebuild_status == "failed":
            reason = ", ".join(self.rebuild_codes) or "no reason code"
            codes = _ordered_codes(set(self.rebuild_codes) | set(failed_own))
            return "failed", codes, sorted(set(ordered + [f"independent rebuild failed: {reason}"]))
        if self.rebuild_status == "insufficient_information":
            if ordered:
                return "failed", _ordered_codes(own_codes), ordered
            return "not_evaluable", [REASON_MISSING_REMARK], []
        if ordered:
            return "failed", _ordered_codes(own_codes), ordered
        return "passed", [], []

    # ... check 1 ...
    def heavy_atom_graph(self) -> dict[str, Any]:
        source_evidence = None
        if self.registered and self.source is not None:
            source_evidence = {
                "heavy_atoms": len(self.source_heavy),
                "heavy_bonds": len(self.source_heavy_bonds),
                "heavy_bonds_by_source_index": [list(pair) for pair in self.source_heavy_bonds],
            }
        sdf_evidence = {
            "heavy_atoms": len(self.sdf_heavy),
            "heavy_bonds": len(self.sdf_heavy_bonds),
            "heavy_bonds_by_sdf_index": [list(pair) for pair in self.sdf_heavy_bonds],
        }
        rebuilt_evidence = None
        rebuilt_pairs: set[tuple[int, int]] = set()
        if self.molecule_present:
            heavy_rebuilt = {
                index
                for index, row in enumerate(self.molecule_atoms)
                if row["element"] != "H"
            }
            for bond in self.molecule["bonds"]:
                first, second = bond["atom_1"], bond["atom_2"]
                if (
                    self.molecule_atoms[first]["element"] != "H"
                    and self.molecule_atoms[second]["element"] != "H"
                ):
                    a = self.sdf_of_pdbqt[first]
                    b = self.sdf_of_pdbqt[second]
                    rebuilt_pairs.add((min(a, b), max(a, b)))
            rebuilt_evidence = {
                "heavy_atoms": len(heavy_rebuilt),
                "heavy_bonds": len(rebuilt_pairs),
                "heavy_bonds_by_sdf_index": [list(pair) for pair in sorted(rebuilt_pairs)],
            }
        tree_evidence = None
        if self.structure_present:
            branches = self.structure["torsion_tree"]["branches"]
            edges = sorted(
                {
                    tuple(
                        sorted(
                            (
                                self.sdf_of_pdbqt[branch["parent"]],
                                self.sdf_of_pdbqt[branch["first"]],
                            )
                        )
                    )
                    for branch in branches
                }
            )
            tree_evidence = {
                "branch_count": len(branches),
                "branch_edges_by_sdf_index": [list(edge) for edge in edges],
            }
        evidence = {
            "source": source_evidence,
            "sdf": sdf_evidence,
            "rebuilt": rebuilt_evidence,
            "torsion_tree": tree_evidence,
        }

        differences: list[str] = []
        if self.registered and self.source is not None:
            if len(self.source_heavy) != len(self.sdf_heavy):
                differences.append(
                    f"source vs sdf: heavy atom count {len(self.source_heavy)} vs "
                    f"{len(self.sdf_heavy)}"
                )
            for position in self.source_heavy:
                sdf_index = self.source_to_sdf.get(position)
                if sdf_index is None:
                    differences.append(
                        f"source vs sdf: source heavy atom {position} has no SDF atom"
                    )
                elif self.source_symbols[position] != self.symbols[sdf_index]:
                    differences.append(
                        f"source vs sdf: source heavy atom {position} is "
                        f"{self.source_symbols[position]!r}, sdf atom {sdf_index} is "
                        f"{self.symbols[sdf_index]!r}"
                    )
            mapped: list[tuple[int, int]] = []
            for first, second in self.source_heavy_bonds:
                a = self.source_to_sdf.get(first)
                b = self.source_to_sdf.get(second)
                if a is None or b is None:
                    differences.append(
                        f"source vs sdf: source bond {[first, second]} has an atom without an "
                        "SDF atom"
                    )
                    continue
                mapped.append((min(a, b), max(a, b)))
            differences.extend(
                _graph_differences(
                    "source vs sdf", mapped, "source", self.sdf_heavy_bonds, "sdf"
                )
            )
        if self.molecule_present and rebuilt_evidence is not None:
            if rebuilt_evidence["heavy_atoms"] != len(self.sdf_heavy):
                differences.append(
                    f"sdf vs rebuilt: heavy atom count {len(self.sdf_heavy)} vs "
                    f"{rebuilt_evidence['heavy_atoms']}"
                )
            differences.extend(
                _graph_differences(
                    "sdf vs rebuilt",
                    sorted(rebuilt_pairs),
                    "rebuilt",
                    self.sdf_heavy_bonds,
                    "sdf",
                )
            )
        for index in range(self.n):
            row = self.retained_row_by_pdbqt[index]
            sdf_index = self.sdf_of_pdbqt[index]
            if row.get("sdf_atom_index") != sdf_index:
                differences.append(
                    f"mapping: retained row of pdbqt atom {index} is sdf atom "
                    f"{row.get('sdf_atom_index')!r}, the reverse index says {sdf_index}"
                )
            if row.get("pdbqt_atom_index") != index:
                differences.append(
                    f"mapping: row for sdf atom {sdf_index} names pdbqt atom "
                    f"{row.get('pdbqt_atom_index')!r}, expected {index}"
                )
            if row.get("element") != self.symbols[sdf_index]:
                differences.append(
                    f"mapping vs sdf: pdbqt atom {index} element {row.get('element')!r} vs sdf "
                    f"atom {sdf_index} {self.symbols[sdf_index]!r}"
                )
            if self.structure_present:
                atom_type = self.structure_atoms[index].get("ad4_atom_type")
                if row.get("ad4_atom_type") != atom_type:
                    differences.append(
                        f"mapping vs pdbqt: pdbqt atom {index} ad4 type "
                        f"{row.get('ad4_atom_type')!r} vs ATOM record {atom_type!r}"
                    )
            if (
                self.molecule_present
                and self.molecule_atoms[index].get("element") != self.symbols[sdf_index]
            ):
                differences.append(
                    f"rebuilt vs sdf: pdbqt atom {index} element "
                    f"{self.molecule_atoms[index].get('element')!r} vs sdf atom {sdf_index} "
                    f"{self.symbols[sdf_index]!r}"
                )
        for row in self.rows:
            if row.get("element") != "H":
                continue
            owner = row.get("owner_sdf_atom_index")
            sdf_index = row["sdf_atom_index"]
            if (
                type(owner) is not int
                or owner < 0
                or (min(owner, sdf_index), max(owner, sdf_index)) not in self.sdf_bonds
            ):
                differences.append(
                    f"mapping vs sdf: hydrogen row sdf atom {sdf_index} owner {owner!r} is "
                    "not bonded to it in the SDF molecule"
                )
        if self.structure_present:
            for position, branch in enumerate(self.structure["torsion_tree"]["branches"]):
                a = self.sdf_of_pdbqt[branch["parent"]]
                b = self.sdf_of_pdbqt[branch["first"]]
                pair = (min(a, b), max(a, b))
                if (
                    pair not in self.sdf_bonds
                    or a not in self.sdf_has_pdbqt_atom
                    or b not in self.sdf_has_pdbqt_atom
                ):
                    differences.append(
                        f"pdbqt vs sdf: torsion branch {position} edge pdbqt "
                        f"({branch['parent']}, {branch['first']}) sdf {list(pair)} is not an "
                        "SDF bond between PDBQT atoms"
                    )
        verdict, codes, diffs = self._finish_molecule_check(
            differences, (REASON_RECONSTRUCTION_MISMATCH,)
        )
        return _check_record(
            "heavy_atom_graph_match", verdict, codes, diffs, evidence
        )

    # ... check 2 ...
    def bond_orders(self) -> dict[str, Any]:
        sdf_map = {
            pair: kind
            for pair, kind in self.sdf_bonds.items()
            if pair[0] in self.sdf_has_pdbqt_atom and pair[1] in self.sdf_has_pdbqt_atom
        }
        to_merged = len(self.sdf_bonds) - len(sdf_map)
        sdf_evidence = {
            "bonds": len(sdf_map),
            "bonds_to_merged_hydrogens": to_merged,
            "by_type": _bond_type_counts(sdf_map.values()),
            "bonds_by_sdf_index": [
                {"atoms": list(pair), "bond_type": sdf_map[pair]} for pair in sorted(sdf_map)
            ],
        }
        rebuilt_map: dict[tuple[int, int], str] = {}
        rebuilt_evidence = None
        if self.molecule_present:
            for bond in self.molecule["bonds"]:
                a = self.sdf_of_pdbqt[bond["atom_1"]]
                b = self.sdf_of_pdbqt[bond["atom_2"]]
                pair = (min(a, b), max(a, b))
                if pair in rebuilt_map:
                    raise InputError(
                        "the rebuild report molecule lists two bonds for the same atom pair",
                        details=[f"rebuild.record.molecule.bonds: duplicate pair {list(pair)}"],
                    )
                rebuilt_map[pair] = bond["bond_type"]
            rebuilt_evidence = {
                "bonds": len(rebuilt_map),
                "by_type": _bond_type_counts(rebuilt_map.values()),
                "bonds_by_sdf_index": [
                    {"atoms": list(pair), "bond_type": rebuilt_map[pair]}
                    for pair in sorted(rebuilt_map)
                ],
            }
        evidence = {
            "comparison_form": "sanitized_toolkit_bond_types",
            "sdf": sdf_evidence,
            "rebuilt": rebuilt_evidence,
        }
        differences: list[str] = []
        if self.molecule_present:
            for pair in sorted(set(sdf_map) | set(rebuilt_map)):
                if pair not in rebuilt_map:
                    differences.append(
                        f"sdf vs rebuilt: rebuilt lacks bond {list(pair)} "
                        f"({sdf_map[pair]}) of the SDF"
                    )
                elif pair not in sdf_map:
                    differences.append(
                        f"sdf vs rebuilt: sdf has no PDBQT bond {list(pair)} "
                        f"({rebuilt_map[pair]}) present in the rebuilt molecule"
                    )
                elif sdf_map[pair] != rebuilt_map[pair]:
                    differences.append(
                        f"sdf vs rebuilt: bond {list(pair)} is {sdf_map[pair]} in the SDF and "
                        f"{rebuilt_map[pair]} in the rebuilt molecule"
                    )
        verdict, codes, diffs = self._finish_molecule_check(
            differences, (REASON_RECONSTRUCTION_MISMATCH,)
        )
        return _check_record("bond_orders_match", verdict, codes, diffs, evidence)

    # ... check 3 ...
    def aromaticity(self) -> dict[str, Any]:
        sdf_evidence = {
            "aromatic_atoms": len(self.aromatic_atoms),
            "aromatic_bonds": len(self.aromatic_bonds),
            "aromatic_atoms_by_sdf_index": list(self.aromatic_atoms),
            "aromatic_bonds_by_sdf_index": [list(pair) for pair in self.aromatic_bonds],
        }
        rebuilt_evidence = None
        if self.molecule_present:
            rebuilt_atoms = sorted(
                self.sdf_of_pdbqt[index]
                for index, row in enumerate(self.molecule_atoms)
                if row.get("aromatic")
            )
            rebuilt_bonds = sorted(
                tuple(
                    sorted(
                        (
                            self.sdf_of_pdbqt[bond["atom_1"]],
                            self.sdf_of_pdbqt[bond["atom_2"]],
                        )
                    )
                )
                for bond in self.molecule["bonds"]
                if bond.get("bond_type") == "aromatic"
            )
            rebuilt_evidence = {
                "aromatic_atoms": len(rebuilt_atoms),
                "aromatic_bonds": len(rebuilt_bonds),
                "aromatic_atoms_by_sdf_index": rebuilt_atoms,
                "aromatic_bonds_by_sdf_index": [list(pair) for pair in rebuilt_bonds],
            }
        ad4 = None
        if self.structure_present:
            ad4 = {
                "atoms_by_sdf_index": sorted(
                    self.sdf_of_pdbqt[index]
                    for index, row in enumerate(self.structure_atoms)
                    if row.get("ad4_atom_type") == "A"
                )
            }
        evidence = {
            "sdf": sdf_evidence,
            "rebuilt": rebuilt_evidence,
            "ad4_aromatic_carbons": ad4,
        }
        differences: list[str] = []
        if self.molecule_present and rebuilt_evidence is not None:
            if rebuilt_evidence["aromatic_atoms_by_sdf_index"] != list(self.aromatic_atoms):
                differences.append(
                    f"sdf vs rebuilt: aromatic atoms {list(self.aromatic_atoms)} vs "
                    f"{rebuilt_evidence['aromatic_atoms_by_sdf_index']}"
                )
            if rebuilt_evidence["aromatic_bonds_by_sdf_index"] != [
                list(pair) for pair in self.aromatic_bonds
            ]:
                differences.append(
                    f"sdf vs rebuilt: aromatic bonds {[list(p) for p in self.aromatic_bonds]} "
                    f"vs {rebuilt_evidence['aromatic_bonds_by_sdf_index']}"
                )
        if ad4 is not None and ad4["atoms_by_sdf_index"] != self.aromatic_carbons:
            differences.append(
                f"sdf vs pdbqt: AD4 type A atoms {ad4['atoms_by_sdf_index']} vs SDF aromatic "
                f"carbons {self.aromatic_carbons}"
            )
        verdict, codes, diffs = self._finish_molecule_check(
            differences, (REASON_AROMATICITY_CONFLICT,)
        )
        return _check_record("aromaticity_match", verdict, codes, diffs, evidence)

    # ... check 4 ...
    def formal_charges(self) -> dict[str, Any]:
        if self.registered and self.source is not None:
            source_evidence = {
                "net_charge": self.source["net_charge"],
                "charged_atoms_by_source_index": [
                    list(entry) for entry in self.source["charged"]
                ],
            }
        else:
            native = self.record.get("native_control")
            net_charge = (
                native.get("component_net_charge") if isinstance(native, Mapping) else None
            )
            source_evidence = {
                "net_charge": net_charge,
                "charged_atoms_by_source_index": None,
            }
        record_evidence = {
            "net_charge": self.record.get("net_charge"),
            "net_charge_change_declared": self.record.get("net_charge_change_declared"),
        }
        sdf_evidence = {
            "net_charge": self.sdf_net_charge,
            "charged_atoms_by_sdf_index": [list(entry) for entry in self.sdf_charged],
        }
        rebuilt_evidence = None
        if self.molecule_present:
            rebuilt_charged = sorted(
                [self.sdf_of_pdbqt[index], row["formal_charge"]]
                for index, row in enumerate(self.molecule_atoms)
                if row["formal_charge"] != 0
            )
            rebuilt_evidence = {
                "net_charge": self.molecule["formal_charge"],
                "charged_atoms_by_sdf_index": rebuilt_charged,
            }
        evidence = {
            "source": source_evidence,
            "record": record_evidence,
            "sdf": sdf_evidence,
            "rebuilt": rebuilt_evidence,
        }
        differences: list[str] = []
        record_net = record_evidence["net_charge"]
        if record_net is None or record_net != self.sdf_net_charge:
            differences.append(
                f"record vs sdf: net charge {record_net!r} vs {self.sdf_net_charge}"
            )
        if record_evidence["net_charge_change_declared"] is not True:
            if source_evidence["net_charge"] is None or (
                source_evidence["net_charge"] != self.sdf_net_charge
            ):
                differences.append(
                    f"source vs sdf: net charge {source_evidence['net_charge']!r} vs "
                    f"{self.sdf_net_charge}"
                )
            if self.registered and self.source is not None:
                mapped: list[list[int]] = []
                for position, charge in self.source["charged"]:
                    sdf_index = self.source_to_sdf.get(position)
                    if sdf_index is None:
                        differences.append(
                            f"source vs sdf: charged source atom {position} has no SDF atom"
                        )
                    else:
                        mapped.append([sdf_index, charge])
                if sorted(mapped) != self.sdf_charged:
                    differences.append(
                        f"source vs sdf: charged atoms {sorted(mapped)} vs {self.sdf_charged}"
                    )
        if self.molecule_present and rebuilt_evidence is not None:
            if rebuilt_evidence["net_charge"] != self.sdf_net_charge:
                differences.append(
                    f"sdf vs rebuilt: net charge {self.sdf_net_charge} vs "
                    f"{rebuilt_evidence['net_charge']}"
                )
            if rebuilt_evidence["charged_atoms_by_sdf_index"] != self.sdf_charged:
                differences.append(
                    f"sdf vs rebuilt: charged atoms {self.sdf_charged} vs "
                    f"{rebuilt_evidence['charged_atoms_by_sdf_index']}"
                )
        verdict, codes, diffs = self._finish_molecule_check(
            differences, (REASON_RECONSTRUCTION_MISMATCH,)
        )
        return _check_record("formal_charges_match", verdict, codes, diffs, evidence)

    # ... check 5 ...
    def partial_charges(self) -> tuple[dict[str, Any], list[str]]:
        charge_model = self.charge_model
        evidence: dict[str, Any] = {
            "charge_model": charge_model,
            "pdbqt_atoms": 0,
            "min_charge": None,
            "max_charge": None,
            "sum_charge": None,
            "formal_charge": self.sdf_net_charge,
            "net_deviation_from_formal_charge": None,
            "non_finite_charges": [],
            "model": None,
        }
        notes: list[str] = []
        if not self.structure_present:
            reason = ", ".join(self.rebuild_codes) or "no reason code"
            codes = _ordered_codes(
                set(self.rebuild_codes) | {REASON_PARTIAL_CHARGE_INVALID}
            )
            check = _check_record(
                "partial_charges_valid",
                "failed",
                codes,
                [f"the PDBQT ATOM records are not readable: {reason}"],
                evidence,
            )
            return check, notes
        written = [float(row["partial_charge"]) for row in self.structure_atoms]
        evidence["pdbqt_atoms"] = len(written)
        non_finite = [
            index for index, value in enumerate(written) if not math.isfinite(value)
        ]
        evidence["non_finite_charges"] = non_finite
        finite = [value for value in written if math.isfinite(value)]
        if finite:
            evidence["min_charge"] = min(finite)
            evidence["max_charge"] = max(finite)
        if len(finite) == len(written):
            total = _round3(math.fsum(finite))
            evidence["sum_charge"] = total
            evidence["net_deviation_from_formal_charge"] = _round3(
                total - self.sdf_net_charge
            )
        model = None
        expected: list[float] = []
        if charge_model == "zero":
            expected = [0.0] * len(written)
            model = {"method": "zero", "model_sum": 0.0}
        else:
            special = sorted(
                {
                    self.symbols[index]
                    for index in range(self.n_sdf)
                    if self.symbols[index] in _GASTEIGER_SPECIAL_ELEMENTS
                }
            )
            if special:
                notes.append(
                    "partial_charges_valid: the Gasteiger model was not recomputed on the SDF "
                    "molecule: contains " + ", ".join(special)
                )
            else:
                try:
                    model_charges: tuple[float, ...] | None = chem.gasteiger_charges(
                        self.sdf_mol
                    )
                except chem.StructureError as exc:
                    model_charges = None
                    notes.append(
                        "partial_charges_valid: the Gasteiger model was not recomputed on the "
                        f"SDF molecule: the toolkit failed: {exc}"
                    )
                if model_charges is not None and not all(
                    math.isfinite(value) for value in model_charges
                ):
                    model_charges = None
                    notes.append(
                        "partial_charges_valid: the Gasteiger model was not recomputed on the "
                        "SDF molecule: the toolkit returned a non-finite charge"
                    )
                if model_charges is not None:
                    expected = [
                        math.fsum(
                            model_charges[index]
                            for index in (
                                self.sdf_of_pdbqt[j],
                                *self.merged_of_pdbqt[j],
                            )
                        )
                        for j in range(len(written))
                    ]
                    model = {
                        "method": "toolkit_gasteiger",
                        "model_sum": _round3(math.fsum(model_charges)),
                    }
        if model is not None:
            deviations = []
            max_deviation = 0.0
            for index, value in enumerate(written):
                deviation = abs(value - expected[index])
                if deviation > max_deviation:
                    max_deviation = deviation
                if deviation > _DEVIATION_BOUND:
                    deviations.append(
                        {
                            "pdbqt_atom_index": index,
                            "written": value,
                            "expected": expected[index],
                        }
                    )
            model["max_abs_deviation"] = max_deviation
            model["deviation_bound"] = _DEVIATION_BOUND
            model["deviations"] = deviations
            evidence["model"] = model
        differences: list[str] = []
        if non_finite:
            verdict = "failed"
            codes = [REASON_PARTIAL_CHARGE_INVALID]
            differences = [
                f"pdbqt atom {index}: partial charge is not finite" for index in non_finite
            ]
        elif model is None:
            verdict = "not_evaluable"
            codes = [REASON_PARTIAL_CHARGE_INVALID]
        elif model["deviations"]:
            verdict = "failed"
            codes = [REASON_PARTIAL_CHARGE_INVALID]
            differences = [
                f"pdbqt atom {entry['pdbqt_atom_index']}: written {entry['written']!r}, "
                f"model {entry['expected']!r}, deviation "
                f"{abs(entry['written'] - entry['expected'])!r} exceeds "
                f"{_DEVIATION_BOUND!r}"
                for entry in model["deviations"]
            ]
        else:
            verdict = "passed"
            codes = []
        check = _check_record(
            "partial_charges_valid",
            verdict,
            codes,
            sorted(set(differences)),
            evidence,
        )
        return check, notes

    # ... check 6 ...
    def _source_undeclared(self) -> list[list[Any]] | None:
        if not self.registered or self.source is None:
            return None
        sdf_to_source = {
            sdf_index: position for position, sdf_index in self.source_to_sdf.items()
        }
        declared = {position for position, _ in self.source["stereo_atoms"]}
        undeclared = []
        for sdf_index, label in self.sdf_perceived_atoms:
            position = sdf_to_source.get(sdf_index)
            if position is None or position not in declared:
                undeclared.append([sdf_index, label])
        return sorted(undeclared)

    def stereochemistry(self) -> dict[str, Any]:
        if self.registered and self.source is not None:
            source_evidence = {
                "declared_atoms_by_source_index": [
                    list(entry) for entry in self.source["stereo_atoms"]
                ],
                "declared_bonds_by_source_index": [
                    list(entry) for entry in self.source["stereo_bonds"]
                ],
            }
        else:
            source_evidence = None
        preservation = self.record.get("stereo_preservation")
        if not isinstance(preservation, Mapping):
            raise InputError(
                "ligand_preparation.record.stereo_preservation: expected the stereo check record",
                details=[f"ligand_preparation.record.stereo_preservation: {preservation!r}"],
            )
        prepared_status = preservation.get("prepared_stereo_status")
        status_value = preservation.get("status")
        if status_value not in ("preserved", "changed", "not_assessed"):
            raise InputError(
                "ligand_preparation.record.stereo_preservation.status: expected preserved, "
                "changed or not_assessed",
                details=[
                    "ligand_preparation.record.stereo_preservation.status: "
                    f"{status_value!r}"
                ],
            )
        if prepared_status not in (
            "none_present",
            "defined",
            "partially_defined",
            "undefined",
            "not_assessed",
        ):
            raise InputError(
                "ligand_preparation.record.stereo_preservation.prepared_stereo_status: "
                "expected a stereo status",
                details=[
                    "ligand_preparation.record.stereo_preservation.prepared_stereo_status: "
                    f"{prepared_status!r}"
                ],
            )
        record_evidence = {
            "prepared_stereo_status": prepared_status,
            "status": status_value,
        }
        sdf_evidence = {
            "perceived_atoms_by_sdf_index": [
                list(entry) for entry in self.sdf_perceived_atoms
            ],
            "perceived_bonds_by_sdf_index": [
                list(entry) for entry in self.sdf_perceived_bonds
            ],
        }
        rebuilt_evidence = None
        if self.molecule_present:
            declared_atoms: list[list[Any]] = []
            declared_bonds: list[list[Any]] = []
            perceived_atoms: list[list[Any]] = []
            perceived_bonds: list[list[Any]] = []
            for element in self.molecule["stereo_elements"]:
                kind = element.get("kind")
                atom_indices = element.get("atoms")
                expected_length = 1 if kind == "atom" else 2
                if (
                    not _is_sequence(atom_indices)
                    or len(atom_indices) != expected_length
                    or any(
                        type(index) is not int or index not in self.sdf_of_pdbqt
                        for index in atom_indices
                    )
                ):
                    raise InputError(
                        "rebuild.record.molecule.stereo_elements: atoms must name PDBQT atoms "
                        "of the mapping",
                        details=[
                            "rebuild.record.molecule.stereo_elements: "
                            f"element {element!r}"
                        ],
                    )
                if kind == "atom":
                    sdf_index = self.sdf_of_pdbqt[atom_indices[0]]
                    if element.get("declared") is not None:
                        declared_atoms.append([sdf_index, element["declared"]])
                    if element.get("perceived") is not None:
                        perceived_atoms.append([sdf_index, element["perceived"]])
                elif kind == "bond":
                    first = self.sdf_of_pdbqt[atom_indices[0]]
                    second = self.sdf_of_pdbqt[atom_indices[1]]
                    pair = [min(first, second), max(first, second)]
                    if element.get("declared") is not None:
                        declared_bonds.append([*pair, element["declared"]])
                    if element.get("perceived") is not None:
                        perceived_bonds.append([*pair, element["perceived"]])
                else:
                    raise InputError(
                        "rebuild.record.molecule.stereo_elements: unknown stereo element kind",
                        details=[
                            "rebuild.record.molecule.stereo_elements: "
                            f"kind {kind!r}"
                        ],
                    )
            rebuilt_evidence = {
                "perceived_atoms_by_sdf_index": sorted(perceived_atoms),
                "perceived_bonds_by_sdf_index": sorted(perceived_bonds),
                "declared_atoms_by_sdf_index": sorted(declared_atoms),
                "declared_bonds_by_sdf_index": sorted(declared_bonds),
            }
        evidence = {
            "source": source_evidence,
            "record": record_evidence,
            "sdf": sdf_evidence,
            "rebuilt": rebuilt_evidence,
            "source_undeclared": self._source_undeclared(),
        }
        differences: list[str] = []
        sdf_atoms_list = [list(entry) for entry in self.sdf_perceived_atoms]
        sdf_bonds_list = [list(entry) for entry in self.sdf_perceived_bonds]
        if self.molecule_present and rebuilt_evidence is not None:
            if rebuilt_evidence["perceived_atoms_by_sdf_index"] != sdf_atoms_list:
                differences.append(
                    f"sdf vs rebuilt perceived atoms: {sdf_atoms_list} vs "
                    f"{rebuilt_evidence['perceived_atoms_by_sdf_index']}"
                )
            if rebuilt_evidence["perceived_bonds_by_sdf_index"] != sdf_bonds_list:
                differences.append(
                    f"sdf vs rebuilt perceived bonds: {sdf_bonds_list} vs "
                    f"{rebuilt_evidence['perceived_bonds_by_sdf_index']}"
                )
            if rebuilt_evidence["declared_atoms_by_sdf_index"] != sdf_atoms_list:
                differences.append(
                    f"sdf vs rebuilt declared atoms: {sdf_atoms_list} vs "
                    f"{rebuilt_evidence['declared_atoms_by_sdf_index']}"
                )
            if rebuilt_evidence["declared_bonds_by_sdf_index"] != sdf_bonds_list:
                differences.append(
                    f"sdf vs rebuilt declared bonds: {sdf_bonds_list} vs "
                    f"{rebuilt_evidence['declared_bonds_by_sdf_index']}"
                )
        status = record_evidence["status"]
        if status == "changed":
            differences.append(
                "record: the ligand preparation record reports changed stereochemistry"
            )
        elif status == "preserved" and self.registered and self.source is not None:
            sdf_atom_map = {index: label for index, label in self.sdf_perceived_atoms}
            sdf_bond_map = {
                (first, second): label for first, second, label in self.sdf_perceived_bonds
            }
            for position, label in self.source["stereo_atoms"]:
                sdf_index = self.source_to_sdf.get(position)
                if sdf_index is None:
                    differences.append(
                        f"source vs sdf: declared stereo atom {position} has no SDF atom"
                    )
                elif sdf_atom_map.get(sdf_index) != label:
                    differences.append(
                        f"source vs sdf: sdf atom {sdf_index} is declared {label} and "
                        f"perceived {sdf_atom_map.get(sdf_index)!r}"
                    )
            for first, second, label in self.source["stereo_bonds"]:
                a = self.source_to_sdf.get(first)
                b = self.source_to_sdf.get(second)
                if a is None or b is None:
                    differences.append(
                        f"source vs sdf: declared stereo bond ({first}, {second}) has an atom "
                        "without an SDF atom"
                    )
                    continue
                pair = (min(a, b), max(a, b))
                if sdf_bond_map.get(pair) != label:
                    differences.append(
                        f"source vs sdf: sdf bond {list(pair)} is declared {label} and "
                        f"perceived {sdf_bond_map.get(pair)!r}"
                    )
        if self.rebuild_status == "failed":
            reason = ", ".join(self.rebuild_codes) or "no reason code"
            codes = _ordered_codes(set(self.rebuild_codes) | {REASON_STEREO_CONFLICT})
            verdict = "failed"
            diffs = sorted(set(differences + [f"independent rebuild failed: {reason}"]))
        elif differences:
            verdict = "failed"
            codes = [REASON_STEREO_CONFLICT]
            diffs = sorted(set(differences))
        elif self.rebuild_status == "insufficient_information":
            verdict = "not_evaluable"
            codes = [REASON_MISSING_REMARK]
            diffs = []
        elif status == "not_assessed":
            verdict = "not_evaluable"
            codes = [REASON_STEREO_CONFLICT]
            diffs = []
        else:
            verdict = "passed"
            codes = []
            diffs = []
        return _check_record("stereochemistry_match", verdict, codes, diffs, evidence)

    # ... check 7 ...
    def atom_counts(self) -> dict[str, Any]:
        if self.registered and self.source is not None:
            source_evidence: dict[str, Any] = {
                "heavy_atoms": len(self.source_heavy),
                "hydrogens": None,
            }
        else:
            native = self.record.get("native_control")
            if not isinstance(native, Mapping):
                native = {}
            source_evidence = {
                "heavy_atoms": native.get("heavy_atom_count"),
                "hydrogens": native.get("hydrogen_atom_count"),
            }
        record_evidence = {"explicit_hydrogen_count": self.record.get("explicit_hydrogen_count")}
        sdf_evidence = {
            "atoms": self.n_sdf,
            "heavy_atoms": len(self.sdf_heavy),
            "hydrogens": len(self.sdf_hydrogens),
        }
        mapping_evidence = {
            "rows": len(self.rows),
            "source_heavy_atoms": self.counts["source_heavy_atoms"],
            "sdf_atoms": self.counts["sdf_atoms"],
            "sdf_heavy_atoms": self.counts["sdf_heavy_atoms"],
            "pdbqt_atoms": self.counts["pdbqt_atoms"],
            "pdbqt_heavy_atoms": self.counts["pdbqt_heavy_atoms"],
            "pdbqt_polar_hydrogens": self.counts["pdbqt_polar_hydrogens"],
            "pdbqt_nonpolar_hydrogens": self.counts["pdbqt_nonpolar_hydrogens"],
            "merged_hydrogens": self.counts["merged_hydrogens"],
        }
        pdbqt_evidence = None
        if self.structure_present:
            types = [row.get("ad4_atom_type") for row in self.structure_atoms]
            pdbqt_evidence = {
                "atoms": len(types),
                "heavy_atoms": sum(
                    1 for kind in types if not str(kind).startswith("H")
                ),
                "polar_hydrogens": sum(
                    1 for kind in types if kind in _POLAR_HYDROGEN_TYPES
                ),
                "nonpolar_hydrogens": sum(
                    1
                    for kind in types
                    if str(kind).startswith("H") and kind not in _POLAR_HYDROGEN_TYPES
                ),
            }
        rebuilt_evidence = None
        bookkeeping: list[dict[str, int]] = []
        if self.molecule_present:
            rebuilt_evidence = {
                key: self.molecule[key]
                for key in (
                    "atom_count",
                    "heavy_atoms",
                    "hydrogen_atoms",
                    "retained_polar_hydrogens",
                    "retained_nonpolar_hydrogens",
                    "merged_hydrogens",
                )
            }
            hydrogen_rows = [row for row in self.rows if row.get("element") == "H"]
            for index in range(self.n):
                mapping_h = sum(
                    1
                    for row in hydrogen_rows
                    if row.get("owner_sdf_atom_index") == self.sdf_of_pdbqt[index]
                )
                atom = self.molecule_atoms[index]
                rebuilt_h = atom["retained_hydrogens"] + atom["merged_hydrogens"]
                if mapping_h != rebuilt_h:
                    bookkeeping.append(
                        {
                            "pdbqt_atom_index": index,
                            "mapping_hydrogens": mapping_h,
                            "rebuilt_hydrogens": rebuilt_h,
                        }
                    )
        pdbqt_atoms = None if pdbqt_evidence is None else pdbqt_evidence["atoms"]
        pdbqt_heavy = None if pdbqt_evidence is None else pdbqt_evidence["heavy_atoms"]
        pdbqt_polar = None if pdbqt_evidence is None else pdbqt_evidence["polar_hydrogens"]
        pdbqt_nonpolar = (
            None if pdbqt_evidence is None else pdbqt_evidence["nonpolar_hydrogens"]
        )
        rebuilt_polar = (
            None if rebuilt_evidence is None else rebuilt_evidence["retained_polar_hydrogens"]
        )
        rebuilt_nonpolar = (
            None
            if rebuilt_evidence is None
            else rebuilt_evidence["retained_nonpolar_hydrogens"]
        )

        def add(left: int | None, right: int | None) -> int | None:
            if left is None or right is None:
                return None
            return left + right

        identities = [
            _identity(
                "sdf_atoms",
                [("sdf", self.n_sdf), ("mapping", mapping_evidence["sdf_atoms"])],
            ),
            _identity(
                "heavy_atoms",
                [
                    ("source", source_evidence["heavy_atoms"]),
                    ("sdf", len(self.sdf_heavy)),
                    ("mapping", mapping_evidence["sdf_heavy_atoms"]),
                    ("pdbqt", pdbqt_heavy),
                    (
                        "rebuilt",
                        None if rebuilt_evidence is None else rebuilt_evidence["heavy_atoms"],
                    ),
                ],
            ),
            _identity(
                "sdf_hydrogens",
                [
                    ("record", record_evidence["explicit_hydrogen_count"]),
                    ("sdf", len(self.sdf_hydrogens)),
                ],
            ),
            _identity(
                "source_hydrogens",
                [
                    ("source", source_evidence["hydrogens"]),
                    ("record", record_evidence["explicit_hydrogen_count"]),
                    ("sdf", len(self.sdf_hydrogens)),
                ],
            ),
            _identity(
                "pdbqt_atoms",
                [
                    ("mapping", mapping_evidence["pdbqt_atoms"]),
                    ("pdbqt", pdbqt_atoms),
                    (
                        "rebuilt",
                        None if rebuilt_evidence is None else rebuilt_evidence["atom_count"],
                    ),
                ],
            ),
            _identity(
                "pdbqt_polar_hydrogens",
                [
                    ("mapping", mapping_evidence["pdbqt_polar_hydrogens"]),
                    ("pdbqt", pdbqt_polar),
                    ("rebuilt", rebuilt_polar),
                ],
            ),
            _identity(
                "pdbqt_nonpolar_hydrogens",
                [
                    ("mapping", mapping_evidence["pdbqt_nonpolar_hydrogens"]),
                    ("pdbqt", pdbqt_nonpolar),
                    ("rebuilt", rebuilt_nonpolar),
                ],
            ),
            _identity(
                "pdbqt_retained_hydrogens",
                [
                    (
                        "mapping",
                        mapping_evidence["pdbqt_polar_hydrogens"]
                        + mapping_evidence["pdbqt_nonpolar_hydrogens"],
                    ),
                    ("pdbqt", add(pdbqt_polar, pdbqt_nonpolar)),
                    ("rebuilt", add(rebuilt_polar, rebuilt_nonpolar)),
                ],
            ),
            _identity(
                "merged_hydrogens",
                [
                    ("mapping", mapping_evidence["merged_hydrogens"]),
                    (
                        "rebuilt",
                        None
                        if rebuilt_evidence is None
                        else rebuilt_evidence["merged_hydrogens"],
                    ),
                ],
            ),
            _identity(
                "hydrogen_accounting",
                [
                    ("sdf", len(self.sdf_hydrogens)),
                    (
                        "mapping",
                        mapping_evidence["pdbqt_polar_hydrogens"]
                        + mapping_evidence["pdbqt_nonpolar_hydrogens"]
                        + mapping_evidence["merged_hydrogens"],
                    ),
                    (
                        "rebuilt",
                        None
                        if rebuilt_evidence is None
                        else rebuilt_evidence["retained_polar_hydrogens"]
                        + rebuilt_evidence["retained_nonpolar_hydrogens"]
                        + rebuilt_evidence["merged_hydrogens"],
                    ),
                ],
            ),
        ]
        evidence = {
            "source": source_evidence,
            "record": record_evidence,
            "sdf": sdf_evidence,
            "mapping": mapping_evidence,
            "pdbqt": pdbqt_evidence,
            "rebuilt": rebuilt_evidence,
            "identities": identities,
            "hydrogen_bookkeeping_mismatches": sorted(
                bookkeeping, key=lambda entry: entry["pdbqt_atom_index"]
            ),
        }
        differences: list[str] = []
        for item in identities:
            if item["equal"] is False:
                text = ", ".join(
                    f"{entry['party']} {entry['value']}" for entry in item["parties"]
                )
                differences.append(f"{item['name']}: {text}")
        for entry in bookkeeping:
            differences.append(
                f"hydrogen bookkeeping of pdbqt atom {entry['pdbqt_atom_index']}: "
                f"mapping {entry['mapping_hydrogens']} vs rebuilt {entry['rebuilt_hydrogens']}"
            )
        if self.rebuild_status == "failed":
            reason = ", ".join(self.rebuild_codes) or "no reason code"
            own = {REASON_RECONSTRUCTION_MISMATCH}
            if differences:
                own.add(REASON_HEAVY_ATOM_COUNT_MISMATCH)
            codes = _ordered_codes(set(self.rebuild_codes) | own)
            verdict = "failed"
            diffs = sorted(set(differences + [f"independent rebuild failed: {reason}"]))
        elif differences:
            verdict = "failed"
            codes = [REASON_HEAVY_ATOM_COUNT_MISMATCH]
            diffs = sorted(set(differences))
        elif self.rebuild_status == "insufficient_information":
            verdict = "not_evaluable"
            codes = [REASON_MISSING_REMARK]
            diffs = []
        else:
            verdict = "passed"
            codes = []
            diffs = []
        return _check_record("atom_counts_match", verdict, codes, diffs, evidence)

    # ... coordinates ...
    def coordinates(self) -> dict[str, Any]:
        tolerance = self.tolerance
        if not self.structure_present:
            reason = ", ".join(self.rebuild_codes) or "no reason code"
            return {
                "verdict": "failed",
                "reason_codes": _ordered_codes(
                    set(self.rebuild_codes) | {REASON_COORDINATE_MISMATCH}
                ),
                "differences": [f"the PDBQT coordinates are not readable: {reason}"],
                "compared_atoms": 0,
                "max_deviation_angstrom": None,
                "max_deviation_atoms": None,
                "declared_coordinate_tolerance_angstrom": tolerance,
            }
        conformer = self.sdf_mol.GetConformer()
        max_deviation = -1.0
        best_atom = None
        for index, atom in enumerate(self.structure_atoms):
            sdf_index = self.sdf_of_pdbqt[index]
            position = conformer.GetAtomPosition(sdf_index)
            dx = float(atom["x"]) - position.x
            dy = float(atom["y"]) - position.y
            dz = float(atom["z"]) - position.z
            deviation = math.sqrt(dx * dx + dy * dy + dz * dz)
            if deviation > max_deviation:
                max_deviation = deviation
                best_atom = {"pdbqt_atom_index": index, "sdf_atom_index": sdf_index}
        if max_deviation <= tolerance:
            return {
                "verdict": "passed",
                "reason_codes": [],
                "differences": [],
                "compared_atoms": self.n,
                "max_deviation_angstrom": max_deviation,
                "max_deviation_atoms": best_atom,
                "declared_coordinate_tolerance_angstrom": tolerance,
            }
        return {
            "verdict": "failed",
            "reason_codes": [REASON_COORDINATE_MISMATCH],
            "differences": [
                f"pdbqt atom {best_atom['pdbqt_atom_index']} (sdf atom "
                f"{best_atom['sdf_atom_index']}): deviation {max_deviation!r} exceeds "
                f"tolerance {tolerance!r}"
            ],
            "compared_atoms": self.n,
            "max_deviation_angstrom": max_deviation,
            "max_deviation_atoms": best_atom,
            "declared_coordinate_tolerance_angstrom": tolerance,
        }


# --- public entry points ------------------------------------------------------------------------
def evaluate_cross_check(
    protocol: Any,
    preparation: Any,
    mapping: Any,
    rebuild: Any,
) -> dict[str, Any]:
    """Compare the parties of one prepared ligand conformer under the seven checks.

    ``protocol`` is a valid docking protocol; ``preparation`` is the object returned by
    :func:`rnp.docking.ligand.prepare_conformer` (or a stand-in with the same ``record`` and
    ``files['ligand_sdf']`` attributes); ``mapping`` is the :class:`AtomMapping` of the same
    conformer and PDBQT bytes; ``rebuild`` is the :class:`LigandRebuild` of the same PDBQT bytes.
    The parties are compared, not re-bound: the caller is responsible for
    :func:`cross_check_ligand`'s binding.  A disagreement between parties becomes a ``failed``
    verdict with its differences; malformed input raises :class:`InputError`.  The returned
    report is validated against the schema and its own consistency checks; a report that fails
    them is a library bug and raises ``RuntimeError``.
    """
    report = getattr(rebuild, "record", None)
    issues = oversized_numbers(report, "rebuild.record") or rebuild_record_problems(
        report, "rebuild.record"
    )
    if not issues:
        if getattr(rebuild, "status", None) != report["status"]:
            issues.append("rebuild.status disagrees with rebuild.record.status")
        codes = getattr(rebuild, "reason_codes", None)
        if not _is_sequence(codes) or list(codes) != report["reason_codes"]:
            issues.append("rebuild.reason_codes disagree with rebuild.record.reason_codes")
        if getattr(rebuild, "sha256", report["pdbqt_sha256"]) != report["pdbqt_sha256"]:
            issues.append("rebuild.sha256 disagrees with rebuild.record.pdbqt_sha256")
        files = getattr(mapping, "files", None)
        inputs = getattr(preparation, "files", None)
        sdf = inputs.get("ligand_sdf") if isinstance(inputs, Mapping) else None
        if isinstance(files, Mapping) and isinstance(sdf, bytes):
            for key, digest in (
                ("ligand_pdbqt", report["pdbqt_sha256"]),
                ("ligand_sdf", hashlib.sha256(sdf).hexdigest()),
            ):
                ref = files.get(key)
                if not isinstance(ref, Mapping) or ref.get("sha256") != digest:
                    issues.append(f"mapping.files.{key}.sha256 disagrees with the input")
    if issues:
        raise InputError("inconsistent independent rebuild evidence", details=issues)
    return _compare_parties(protocol, preparation, mapping, rebuild)


def _compare_parties(
    protocol: Any, preparation: Any, mapping: Any, rebuild: Any
) -> dict[str, Any]:
    """Compare already validated parties. Unit tests inject individual differences here."""
    protocol_id = validate_protocol(protocol)
    record = getattr(preparation, "record", None)
    if not isinstance(record, Mapping):
        raise InputError(
            "preparation.record: expected the ligand preparation record mapping",
            details=[f"preparation.record: got {type(record).__name__}"],
        )
    if record.get("protocol_id") != protocol_id:
        raise InputError(
            "the ligand preparation record was recorded under a different protocol",
            details=[
                f"ligand_preparation.record.protocol_id: {record.get('protocol_id')!r}",
                f"protocol: this protocol derives {protocol_id!r}",
            ],
        )
    for key, pattern in (
        ("ligand_state_id", r"LSTATE-[0-9a-f]{12}"),
        ("conformer_id", r"CONF-[0-9a-f]{12}"),
    ):
        value = record.get(key)
        if not isinstance(value, str) or re.fullmatch(pattern, value) is None:
            raise InputError(
                f"ligand_preparation.record.{key}: expected the recorded identifier",
                details=[f"ligand_preparation.record.{key}: {value!r}"],
            )
    files = getattr(preparation, "files", None)
    sdf_bytes = files.get("ligand_sdf") if isinstance(files, Mapping) else None
    if type(sdf_bytes) is not bytes:
        raise InputError(
            "preparation.files: expected the recorded ligand_sdf SD-file bytes",
            details=[
                "preparation.files.ligand_sdf: expected bytes, got "
                f"{type(sdf_bytes).__name__ if sdf_bytes is not None else 'nothing'}"
            ],
        )
    parties = _Parties(protocol, record, sdf_bytes, mapping, rebuild)

    heavy = parties.heavy_atom_graph()
    bond_orders = parties.bond_orders()
    aromaticity = parties.aromaticity()
    formal_charges = parties.formal_charges()
    partial_charges, notes = parties.partial_charges()
    stereochemistry = parties.stereochemistry()
    atom_counts = parties.atom_counts()
    coordinates = parties.coordinates()
    checks = {
        "heavy_atom_graph_match": heavy,
        "bond_orders_match": bond_orders,
        "aromaticity_match": aromaticity,
        "formal_charges_match": formal_charges,
        "partial_charges_valid": partial_charges,
        "stereochemistry_match": stereochemistry,
        "atom_counts_match": atom_counts,
    }
    verdicts = [checks[name]["verdict"] for name in CHECK_NAMES] + [coordinates["verdict"]]
    if STATUS_FAILED in verdicts:
        status = STATUS_FAILED
    elif all(verdict == STATUS_PASSED for verdict in verdicts):
        status = STATUS_PASSED
    else:
        status = STATUS_NOT_EVALUABLE
    codes: set[str] = set(coordinates["reason_codes"])
    for name in CHECK_NAMES:
        codes.update(checks[name]["reason_codes"])
    report = {
        "schema_version": "1.0",
        "ligand_source": copy.deepcopy(dict(record["ligand_source"])),
        "ligand_state_id": record.get("ligand_state_id"),
        "conformer_id": record.get("conformer_id"),
        "protocol_id": protocol_id,
        "status": status,
        "reason_codes": _ordered_codes(codes),
        "files": {
            "ligand_sdf": copy.deepcopy(dict(parties.mapping_files["ligand_sdf"])),
            "ligand_pdbqt": copy.deepcopy(dict(parties.mapping_files["ligand_pdbqt"])),
        },
        "rebuild": {
            "status": parties.rebuild_status,
            "reason_codes": list(parties.rebuild_codes),
            "pdbqt_sha256": parties.rebuild_record.get("pdbqt_sha256"),
            "toolkit_version": parties.rebuild_record.get("toolkit_version"),
            "structure_present": parties.structure_present,
            "molecule_present": parties.molecule_present,
        },
        "charge_model": parties.charge_model,
        "checks": checks,
        "coordinates": coordinates,
        "notes": sorted(set(notes)),
    }
    problems = cross_check_record_problems(report, "cross-check report")
    if problems:
        raise RuntimeError(
            "cross-check report fails its schema or its own consistency checks "
            "(library bug): " + "; ".join(problems)
        )
    return report


def cross_check_ligand(
    protocol: Any,
    preparation: Any,
    pdbqt: Any,
    *,
    source_atoms: Sequence[tuple[str, str]] | None = None,
    directory: str = "cross_checks",
    pdbqt_path: str | None = None,
) -> CrossCheck:
    """Run the seven-item cross-check on one written PDBQT result.

    The inputs are bound before any comparison: :func:`rnp.docking.mapping.build_atom_mapping`
    re-derives the atom mapping from the preparation record, the recorded SD bytes, the written
    PDBQT bytes and the Meeko setup facts (all of its :class:`InputError` checks apply; a frozen
    control uses the component atom table bound to the preparation when ``source_atoms`` is not
    given), and the independent rebuild runs on the exact PDBQT bytes.  Nothing is written to
    disk.  The returned :class:`CrossCheck` carries the schema-valid report, the mapping and the
    rebuild result.
    """
    validate_protocol(protocol)
    record = getattr(preparation, "record", None)
    bound_source_atoms = source_atoms
    if (
        bound_source_atoms is None
        and isinstance(record, Mapping)
        and isinstance(record.get("ligand_source"), Mapping)
        and record["ligand_source"].get("kind") == "frozen_control"
    ):
        verified = getattr(preparation, "verified_control_source_atoms", None)
        if callable(verified):
            bound_source_atoms = verified()
    mapping = build_atom_mapping(
        protocol,
        preparation,
        pdbqt,
        source_atoms=bound_source_atoms,
        directory=directory,
        pdbqt_path=pdbqt_path,
    )
    pdbqt_bytes = getattr(pdbqt, "pdbqt", None)
    if type(pdbqt_bytes) is not bytes:
        raise InputError(
            "pdbqt.pdbqt: expected the written PDBQT bytes",
            details=[f"pdbqt.pdbqt: got {type(pdbqt_bytes).__name__}"],
        )
    rebuild = rebuild_ligand_from_pdbqt(pdbqt_bytes)
    report = evaluate_cross_check(protocol, preparation, mapping, rebuild)
    return CrossCheck(
        record=report,
        mapping=mapping,
        rebuild=rebuild,
        notes=tuple(report["notes"]),
    )


# --- record checker ----------------------------------------------------------------------------
def _pairs_problems(
    pairs: Any, path: str, location: str, problems: list[str]
) -> None:
    if not isinstance(pairs, list) or any(
        len(pair) != 2 or not (0 <= pair[0] < pair[1]) for pair in pairs
    ):
        problems.append(f"{location}: {path}: expected pairs [a, b] with 0 <= a < b")
        return
    if pairs != sorted(pairs):
        problems.append(f"{location}: {path}: expected sorted pairs")


def cross_check_record_problems(record: Any, location: str = "cross_check") -> list[str]:
    """Return the problems of one cross-check report beyond its schema, each naming the field.

    The schema is validated first (via :func:`rnp.config.validate_document`, converting
    :class:`rnp.errors.ConfigError` into problem strings).  When the schema passes, the report
    is checked for what can be verified without the recorded bytes: integer fields, reason-code
    order and the top-level union, sorted unique differences and notes, counts against list
    lengths, bond-type histograms, identity arithmetic, deviation bounds and the coordinate
    verdict against its tolerance.  An empty list means the report is internally consistent;
    verifying the evidence itself still needs the recorded bytes and a fresh
    :func:`cross_check_ligand` call.
    """
    problems = oversized_numbers(record, location)
    if problems:
        return problems
    problems = [f"{location}: {note}" for note in number_problems(record)]
    try:
        validate_document(record, SCHEMA_NAME, f"{location} report")
    except ConfigError as error:
        prefix = f"{location} report: "
        problems.extend(
            f"{location}: {detail[len(prefix):] if detail.startswith(prefix) else detail}"
            for detail in error.details
        )
        return problems

    def check_numbers(value: Any, path: str, key: str | None = None) -> None:
        if isinstance(value, dict):
            for child_key, item in value.items():
                check_numbers(item, f"{path}.{child_key}", child_key)
        elif isinstance(value, list):
            for index, item in enumerate(value):
                check_numbers(item, f"{path}[{index}]", key)
        elif isinstance(value, float) and key not in _REAL_FIELDS:
            problems.append(f"{location}: {path}: expected an integer, got float {value!r}")

    check_numbers(record, location)
    if problems:
        return problems

    checks = record["checks"]
    summary = record["rebuild"]
    if record["files"]["ligand_pdbqt"]["sha256"] != summary["pdbqt_sha256"]:
        problems.append(
            f"{location}: files.ligand_pdbqt.sha256: does not equal rebuild.pdbqt_sha256"
        )
    if summary["reason_codes"] != [
        code for code in REBUILD_REASON_CODES if code in set(summary["reason_codes"])
    ]:
        problems.append(
            f"{location}: rebuild.reason_codes: expected sorted in the rebuild enum order"
        )
    if record["notes"] != sorted(set(record["notes"])):
        problems.append(f"{location}: notes: expected sorted unique strings")

    all_codes: set[str] = set(record["coordinates"]["reason_codes"])
    for name in CHECK_NAMES:
        check = checks[name]
        codes = check["reason_codes"]
        if codes != [code for code in _REASON_ORDER if code in set(codes)]:
            problems.append(
                f"{location}: checks.{name}.reason_codes: expected sorted in the reason code "
                "enum order"
            )
        if check["differences"] != sorted(set(check["differences"])):
            problems.append(
                f"{location}: checks.{name}.differences: expected sorted unique strings"
            )
        all_codes.update(codes)
    coordinates = record["coordinates"]
    if coordinates["reason_codes"] != [
        code for code in _REASON_ORDER if code in set(coordinates["reason_codes"])
    ]:
        problems.append(
            f"{location}: coordinates.reason_codes: expected sorted in the reason code enum order"
        )
    if coordinates["differences"] != sorted(set(coordinates["differences"])):
        problems.append(
            f"{location}: coordinates.differences: expected sorted unique strings"
        )
    expected_top = [code for code in _REASON_ORDER if code in all_codes]
    if record["reason_codes"] != expected_top:
        problems.append(
            f"{location}: reason_codes: expected the sorted union of the check and coordinate "
            f"reason codes {expected_top}"
        )

    # ---- check 1: heavy atom graph
    evidence = checks["heavy_atom_graph_match"]["evidence"]
    for side, suffix in (
        ("source", "source_index"),
        ("sdf", "sdf_index"),
        ("rebuilt", "sdf_index"),
    ):
        part = evidence[side]
        if part is None:
            continue
        path = f"checks.heavy_atom_graph_match.evidence.{side}.heavy_bonds_by_{suffix}"
        if part["heavy_bonds"] != len(part[f"heavy_bonds_by_{suffix}"]):
            problems.append(
                f"{location}: {path}: heavy_bonds {part['heavy_bonds']} differs from the "
                f"{len(part[f'heavy_bonds_by_{suffix}'])} listed pair(s)"
            )
        _pairs_problems(part[f"heavy_bonds_by_{suffix}"], path, location, problems)
    tree = evidence["torsion_tree"]
    if tree is not None:
        path = "checks.heavy_atom_graph_match.evidence.torsion_tree.branch_edges_by_sdf_index"
        if tree["branch_count"] != len(tree["branch_edges_by_sdf_index"]):
            problems.append(
                f"{location}: {path}: branch_count {tree['branch_count']} differs from the "
                f"{len(tree['branch_edges_by_sdf_index'])} listed edge(s)"
            )
        _pairs_problems(tree["branch_edges_by_sdf_index"], path, location, problems)

    # ---- check 2: bond orders
    evidence = checks["bond_orders_match"]["evidence"]
    for side in ("sdf", "rebuilt"):
        part = evidence[side]
        if part is None:
            continue
        path = f"checks.bond_orders_match.evidence.{side}.bonds_by_sdf_index"
        entries = part["bonds_by_sdf_index"]
        if part["bonds"] != len(entries):
            problems.append(
                f"{location}: {path}: bonds {part['bonds']} differs from the "
                f"{len(entries)} listed bond(s)"
            )
        if sum(part["by_type"].values()) != part["bonds"]:
            problems.append(
                f"{location}: checks.bond_orders_match.evidence.{side}.by_type: counts do not "
                f"sum to bonds {part['bonds']}"
            )
        histogram = {kind: 0 for kind in _BOND_TYPES}
        sorted_entries = sorted(entries, key=lambda entry: entry["atoms"])
        for entry in entries:
            atoms = entry["atoms"]
            if not (len(atoms) == 2 and 0 <= atoms[0] < atoms[1]):
                problems.append(
                    f"{location}: {path}: expected atoms [a, b] with 0 <= a < b"
                )
                break
            histogram[entry["bond_type"]] += 1
        if entries != sorted_entries:
            problems.append(f"{location}: {path}: expected entries sorted by atom pair")
        if histogram != part["by_type"]:
            problems.append(
                f"{location}: checks.bond_orders_match.evidence.{side}.by_type: does not match "
                "the listed bonds"
            )

    # ---- check 3: aromaticity
    evidence = checks["aromaticity_match"]["evidence"]
    for side in ("sdf", "rebuilt"):
        part = evidence[side]
        if part is None:
            continue
        base = f"checks.aromaticity_match.evidence.{side}"
        atoms = part["aromatic_atoms_by_sdf_index"]
        bonds = part["aromatic_bonds_by_sdf_index"]
        if part["aromatic_atoms"] != len(atoms):
            problems.append(
                f"{location}: {base}.aromatic_atoms: differs from the {len(atoms)} listed atom(s)"
            )
        if part["aromatic_bonds"] != len(bonds):
            problems.append(
                f"{location}: {base}.aromatic_bonds: differs from the {len(bonds)} listed bond(s)"
            )
        if atoms != sorted(set(atoms)):
            problems.append(
                f"{location}: {base}.aromatic_atoms_by_sdf_index: expected sorted unique indices"
            )
        _pairs_problems(bonds, f"{base}.aromatic_bonds_by_sdf_index", location, problems)
    ad4 = evidence["ad4_aromatic_carbons"]
    if ad4 is not None and ad4["atoms_by_sdf_index"] != sorted(set(ad4["atoms_by_sdf_index"])):
        problems.append(
            f"{location}: checks.aromaticity_match.evidence.ad4_aromatic_carbons."
            "atoms_by_sdf_index: expected sorted unique indices"
        )

    # ---- check 4: formal charges
    evidence = checks["formal_charges_match"]["evidence"]
    for side in ("sdf", "rebuilt"):
        part = evidence[side]
        if part is None:
            continue
        entries = part["charged_atoms_by_sdf_index"]
        path = f"checks.formal_charges_match.evidence.{side}.charged_atoms_by_sdf_index"
        if entries != sorted(entries, key=lambda entry: entry[0]):
            problems.append(f"{location}: {path}: expected sorted by atom index")
        if any(len(entry) != 2 or entry[1] == 0 for entry in entries):
            problems.append(
                f"{location}: {path}: expected [atom_index, nonzero charge] pairs"
            )
        if part["net_charge"] != sum(entry[1] for entry in entries):
            problems.append(
                f"{location}: checks.formal_charges_match.evidence.{side}.net_charge: differs "
                "from the sum of the charged atoms"
            )
    source = evidence["source"]
    if source["charged_atoms_by_source_index"] is not None:
        entries = source["charged_atoms_by_source_index"]
        path = "checks.formal_charges_match.evidence.source.charged_atoms_by_source_index"
        if entries != sorted(entries, key=lambda entry: entry[0]):
            problems.append(f"{location}: {path}: expected sorted by atom index")
        if any(len(entry) != 2 or entry[1] == 0 for entry in entries):
            problems.append(f"{location}: {path}: expected [atom_index, nonzero charge] pairs")
        if source["net_charge"] != sum(entry[1] for entry in entries):
            problems.append(
                f"{location}: checks.formal_charges_match.evidence.source.net_charge: differs "
                "from the sum of the charged atoms"
            )

    # ---- check 5: partial charges
    check = checks["partial_charges_valid"]
    evidence = check["evidence"]
    model = evidence["model"]
    if model is not None:
        base = "checks.partial_charges_valid.evidence.model"
        deviations = model["deviations"]
        if deviations != sorted(deviations, key=lambda entry: entry["pdbqt_atom_index"]):
            problems.append(f"{location}: {base}.deviations: expected sorted by pdbqt_atom_index")
        indices = [entry["pdbqt_atom_index"] for entry in deviations]
        if len(set(indices)) != len(indices):
            problems.append(f"{location}: {base}.deviations: duplicate pdbqt_atom_index")
        bound = model["deviation_bound"]
        max_deviation = model["max_abs_deviation"]
        if not (bound > 0):
            problems.append(f"{location}: {base}.deviation_bound: expected a positive number")
        if not (max_deviation >= 0):
            problems.append(f"{location}: {base}.max_abs_deviation: expected a non-negative number")
        for entry in deviations:
            difference = abs(entry["written"] - entry["expected"])
            if not (difference > bound):
                problems.append(
                    f"{location}: {base}.deviations: pdbqt atom {entry['pdbqt_atom_index']} "
                    f"(deviation {difference!r}) does not exceed deviation_bound {bound!r}"
                )
            if difference > max_deviation:
                problems.append(
                    f"{location}: {base}.max_abs_deviation: {max_deviation!r} is below the "
                    f"deviation {difference!r} of pdbqt atom {entry['pdbqt_atom_index']}"
                )
        if (len(deviations) > 0) != (max_deviation > bound):
            problems.append(
                f"{location}: {base}: deviations must be non-empty exactly when "
                "max_abs_deviation exceeds deviation_bound"
            )
        if not math.isfinite(model["model_sum"]):
            problems.append(f"{location}: {base}.model_sum: expected a finite number")
    elif check["verdict"] == "not_evaluable" and evidence["non_finite_charges"]:
        problems.append(
            f"{location}: checks.partial_charges_valid.evidence.non_finite_charges: "
            "a non-evaluable check with a missing model must have finite charges"
        )
    if (
        check["verdict"] == "not_evaluable"
        and model is not None
        and not evidence["non_finite_charges"]
    ):
        problems.append(
            f"{location}: checks.partial_charges_valid.verdict: not_evaluable without a missing "
            "charge model"
        )

    # ---- check 6: stereochemistry
    evidence = checks["stereochemistry_match"]["evidence"]
    for side in ("sdf", "rebuilt"):
        part = evidence[side]
        if part is None:
            continue
        base = f"checks.stereochemistry_match.evidence.{side}"
        for key in ("perceived_atoms_by_sdf_index", "declared_atoms_by_sdf_index"):
            if key not in part:
                continue
            entries = part[key]
            if entries != sorted(entries, key=lambda entry: (entry[0], entry[1])):
                problems.append(f"{location}: {base}.{key}: expected sorted [atom, label] pairs")
        for key in ("perceived_bonds_by_sdf_index", "declared_bonds_by_sdf_index"):
            if key not in part:
                continue
            entries = part[key]
            if entries != sorted(entries, key=lambda entry: (entry[0], entry[1], entry[2])):
                problems.append(
                    f"{location}: {base}.{key}: expected sorted [atom, atom, label] entries"
                )
            if any(len(entry) != 3 or entry[0] >= entry[1] for entry in entries):
                problems.append(
                    f"{location}: {base}.{key}: expected entries [a, b, label] with a < b"
                )
    source = evidence["source"]
    if source is not None:
        base = "checks.stereochemistry_match.evidence.source"
        for key in ("declared_atoms_by_source_index", "declared_bonds_by_source_index"):
            entries = source[key]
            if key == "declared_atoms_by_source_index":
                if entries != sorted(entries, key=lambda entry: (entry[0], entry[1])):
                    problems.append(f"{location}: {base}.{key}: expected sorted entries")
            else:
                if entries != sorted(entries, key=lambda entry: (entry[0], entry[1], entry[2])):
                    problems.append(f"{location}: {base}.{key}: expected sorted entries")
                if any(len(entry) != 3 or entry[0] >= entry[1] for entry in entries):
                    problems.append(
                        f"{location}: {base}.{key}: expected entries [a, b, label] with a < b"
                    )
    undeclared = evidence["source_undeclared"]
    if undeclared is not None and undeclared != sorted(
        undeclared, key=lambda entry: (entry[0], entry[1])
    ):
        problems.append(
            f"{location}: checks.stereochemistry_match.evidence.source_undeclared: expected "
            "sorted [atom, label] entries"
        )
    frozen = record["ligand_source"]["kind"] == "frozen_control"
    if frozen != (source is None) or frozen != (undeclared is None):
        problems.append(
            f"{location}: checks.stereochemistry_match.evidence: source and source_undeclared "
            "must be null exactly for a frozen control"
        )

    problems.extend(_crosscheck_graph.problems(record, location))
    problems.extend(_crosscheck_charge.problems(record, location))
    problems.extend(_crosscheck_counts.problems(record, location))
    return sorted(set(problems))


__all__ = [
    "CHECK_NAMES",
    "CHECK_VERDICTS",
    "IDENTITY_NAMES",
    "SCHEMA_NAME",
    "CrossCheck",
    "cross_check_ligand",
    "cross_check_record_problems",
    "evaluate_cross_check",
]
