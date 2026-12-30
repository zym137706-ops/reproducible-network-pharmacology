"""M3.3.4 independent PDBQT rebuild: literal-text unit tests, no Meeko needed.

Every PDBQT text below is a byte-exact copy of the probe output of the locked dock
environment (Linux x86_64, CPython 3.12.16, Meeko 0.9.0, RDKit 2026.09.1) for the synthetic
M3.3.2/M3.3.3 sample cells; the mutated negative texts and the two constructed variants
(wrapped REMARK pair lines, Flexibility Score REMARK) are derived from those literals by
explicit string edits. Nothing here is real research data and nothing claims that a rebuilt
ligand binds, is active or was validated: the tests pin that the PDBQT bytes alone suffice
(or fail explicitly) to rebuild the molecule, nothing more.
"""

from __future__ import annotations

import copy
import inspect

import pytest
from jsonschema import Draft202012Validator

from rnp.config import load_schema
from rnp.docking import rebuild as rebuild_module
from rnp.docking.pdbqt import _InvalidStructure, _parse_structure
from rnp.docking.rebuild import (
    STATUS_FAILED,
    STATUS_INSUFFICIENT_INFORMATION,
    STATUS_REBUILT,
    LigandRebuild,
    rebuild_ligand_from_pdbqt,
    rebuild_record_problems,
)
from rnp.errors import InputError
from rnp.structures import chem

REBUILD = "dock_pdbqt_rebuild"

# --- byte-exact Meeko texts (probe output of the locked environment) ---------------------------
ETHANOL_H_LINES = (
    "REMARK SMILES CCO",
    "REMARK SMILES IDX 1 1 2 2 3 3",
    "REMARK H PARENT 3 4",
    "REMARK INDEX MAP 1 1 2 2 3 3 9 4",
    "ROOT",
    "ATOM      1  C   UNL     1      -0.819   0.382  -0.230  1.00  0.00    +0.034 C ",
    "ATOM      2  C   UNL     1       0.321  -0.613  -0.307  1.00  0.00    +0.152 C ",
    "ENDROOT",
    "BRANCH   2   3",
    "ATOM      3  O   UNL     1       1.500   0.035  -0.764  1.00  0.00    -0.397 OA",
    "ATOM      4  H   UNL     1       1.710   0.741  -0.130  1.00  0.00    +0.210 HD",
    "ENDBRANCH   2   3",
    "TORSDOF 1",
)
ETHANOL_ALL_LINES = (
    "REMARK SMILES CCO",
    "REMARK SMILES IDX 2 1 1 4 3 8",
    "REMARK H PARENT 2 2 2 3 1 5 1 6 1 7 3 9",
    "REMARK INDEX MAP 2 1 7 2 8 3 1 4 4 5 5 6 6 7 3 8 9 9",
    "ROOT",
    "ATOM      1  C   UNL     1       0.321  -0.613  -0.307  1.00  0.00    +0.040 C ",
    "ATOM      2  H   UNL     1       0.080  -1.417  -1.008  1.00  0.00    +0.056 H ",
    "ATOM      3  H   UNL     1       0.521  -1.057   0.673  1.00  0.00    +0.056 H ",
    "ENDROOT",
    "BRANCH   1   4",
    "ATOM      4  C   UNL     1      -0.819   0.382  -0.230  1.00  0.00    -0.042 C ",
    "ATOM      5  H   UNL     1      -1.739  -0.105   0.105  1.00  0.00    +0.025 H ",
    "ATOM      6  H   UNL     1      -0.578   1.194   0.463  1.00  0.00    +0.025 H ",
    "ATOM      7  H   UNL     1      -0.997   0.840  -1.208  1.00  0.00    +0.025 H ",
    "ENDBRANCH   1   4",
    "BRANCH   1   8",
    "ATOM      8  O   UNL     1       1.500   0.035  -0.764  1.00  0.00    -0.397 OA",
    "ATOM      9  H   UNL     1       1.710   0.741  -0.130  1.00  0.00    +0.210 HD",
    "ENDBRANCH   1   8",
    "TORSDOF 2",
)
ETHANOL_HD_LINES = (
    "REMARK SMILES CCO",
    "REMARK SMILES IDX 1 1 2 5 3 6",
    "REMARK H PARENT 1 2 1 3 1 4 2 7 2 8",
    "REMARK INDEX MAP 1 1 4 2 5 3 6 4 2 5 3 6 7 7 8 8",
    "ROOT",
    "ATOM      1  C   UNL     1      -0.819   0.382  -0.230  1.00  0.00    -0.042 C ",
    "ATOM      2  H   UNL     1      -1.739  -0.105   0.105  1.00  0.00    +0.025 H ",
    "ATOM      3  H   UNL     1      -0.578   1.194   0.463  1.00  0.00    +0.025 H ",
    "ATOM      4  H   UNL     1      -0.997   0.840  -1.208  1.00  0.00    +0.025 H ",
    "ENDROOT",
    "BRANCH   1   5",
    "ATOM      5  C   UNL     1       0.321  -0.613  -0.307  1.00  0.00    +0.040 C ",
    "ATOM      6  O   UNL     1       1.500   0.035  -0.764  1.00  0.00    -0.187 OA",
    "ATOM      7  H   UNL     1       0.080  -1.417  -1.008  1.00  0.00    +0.056 H ",
    "ATOM      8  H   UNL     1       0.521  -1.057   0.673  1.00  0.00    +0.056 H ",
    "ENDBRANCH   1   5",
    "TORSDOF 1",
)
LACTATE_LINES = (
    "REMARK SMILES C[C@H](O)C(=O)[O-]",
    "REMARK SMILES IDX 1 1 2 2 3 3 4 5 5 6 6 7",
    "REMARK H PARENT 3 4",
    "REMARK INDEX MAP 1 1 2 2 3 3 11 4 4 5 5 6 6 7",
    "ROOT",
    "ATOM      1  C   UNL     1      -0.510  -1.045   0.163  1.00  0.00    +0.045 C ",
    "ATOM      2  C   UNL     1       0.318   0.046  -0.489  1.00  0.00    +0.157 C ",
    "ENDROOT",
    "BRANCH   2   3",
    "ATOM      3  O   UNL     1       1.667  -0.102  -0.257  1.00  0.00    -0.387 OA",
    "ATOM      4  H   UNL     1       1.891  -0.127   0.709  1.00  0.00    +0.211 HD",
    "ENDBRANCH   2   3",
    "BRANCH   2   5",
    "ATOM      5  C   UNL     1      -0.233   1.325   0.035  1.00  0.00    +0.070 C ",
    "ATOM      6  O   UNL     1       0.419   2.021   0.859  1.00  0.00    -0.547 OA",
    "ATOM      7  O   UNL     1      -1.488   1.715  -0.422  1.00  0.00    -0.547 OA",
    "ENDBRANCH   2   5",
    "TORSDOF 2",
)
PHENOL_LINES = (
    "REMARK SMILES Oc1ccccc1",
    "REMARK SMILES IDX 1 1 2 3 3 4 4 5 5 6 7 7 6 8",
    "REMARK H PARENT 1 2",
    "REMARK INDEX MAP 7 1 13 2 6 3 1 4 2 5 3 6 5 7 4 8",
    "ROOT",
    "ATOM      1  O   UNL     1       2.485   0.058   0.203  1.00  0.00    -0.508 OA",
    "ATOM      2  H   UNL     1       2.826  -0.805  -0.080  1.00  0.00    +0.293 HD",
    "ENDROOT",
    "BRANCH   1   3",
    "ATOM      3  C   UNL     1       1.125   0.040   0.097  1.00  0.00    +0.115 A ",
    "ATOM      4  C   UNL     1       0.448  -1.089  -0.355  1.00  0.00    +0.046 A ",
    "ATOM      5  C   UNL     1      -0.945  -1.062  -0.447  1.00  0.00    +0.004 A ",
    "ATOM      6  C   UNL     1      -1.648   0.090  -0.088  1.00  0.00    +0.000 A ",
    "ATOM      7  C   UNL     1       0.432   1.191   0.456  1.00  0.00    +0.046 A ",
    "ATOM      8  C   UNL     1      -0.959   1.216   0.363  1.00  0.00    +0.004 A ",
    "ENDBRANCH   1   3",
    "TORSDOF 1",
)
FLUORO_LINES = (
    "REMARK SMILES C[C@@H](O)F",
    "REMARK SMILES IDX 2 1 4 2 1 4 3 8",
    "REMARK H PARENT 2 3 1 5 1 6 1 7 3 9",
    "REMARK INDEX MAP 2 1 3 2 8 3 1 4 5 5 6 6 7 7 4 8 9 9",
    "ROOT",
    "ATOM      1  C   UNL     1      -0.398  -0.351  -0.469  1.00  0.00    +0.193 C ",
    "ATOM      2  F   UNL     1      -0.275  -0.276  -1.816  1.00  0.00    -0.217 F ",
    "ATOM      3  H   UNL     1      -0.688  -1.369  -0.195  1.00  0.00    +0.097 H ",
    "ENDROOT",
    "BRANCH   1   4",
    "ATOM      4  C   UNL     1       0.896   0.072   0.182  1.00  0.00    -0.009 C ",
    "ATOM      5  H   UNL     1       0.804   0.069   1.273  1.00  0.00    +0.029 H ",
    "ATOM      6  H   UNL     1       1.164   1.089  -0.122  1.00  0.00    +0.029 H ",
    "ATOM      7  H   UNL     1       1.713  -0.591  -0.114  1.00  0.00    +0.029 H ",
    "ENDBRANCH   1   4",
    "BRANCH   1   8",
    "ATOM      8  O   UNL     1      -1.433   0.547  -0.139  1.00  0.00    -0.364 OA",
    "ATOM      9  H   UNL     1      -1.783   0.809  -1.008  1.00  0.00    +0.214 HD",
    "ENDBRANCH   1   8",
    "TORSDOF 2",
)
BUTENE_LINES = (
    "REMARK SMILES C/C=C/C",
    "REMARK SMILES IDX 2 1 3 2 1 5 4 9",
    "REMARK H PARENT 2 3 3 4 1 6 1 7 1 8 4 10 4 11 4 12",
    "REMARK INDEX MAP 2 1 3 2 8 3 9 4 1 5 5 6 6 7 7 8 4 9 10 10 11 11 12 12",
    "ROOT",
    "ATOM      1  C   UNL     1      -0.488   0.325  -0.326  1.00  0.00    -0.092 C ",
    "ATOM      2  C   UNL     1       0.488  -0.325   0.326  1.00  0.00    -0.092 C ",
    "ATOM      3  H   UNL     1      -0.236   1.028  -1.117  1.00  0.00    +0.057 H ",
    "ATOM      4  H   UNL     1       0.236  -1.028   1.117  1.00  0.00    +0.057 H ",
    "ENDROOT",
    "BRANCH   1   5",
    "ATOM      5  C   UNL     1      -1.944   0.150  -0.039  1.00  0.00    -0.047 C ",
    "ATOM      6  H   UNL     1      -2.383   1.107   0.255  1.00  0.00    +0.027 H ",
    "ATOM      7  H   UNL     1      -2.124  -0.570   0.765  1.00  0.00    +0.027 H ",
    "ATOM      8  H   UNL     1      -2.460  -0.205  -0.936  1.00  0.00    +0.027 H ",
    "ENDBRANCH   1   5",
    "BRANCH   2   9",
    "ATOM      9  C   UNL     1       1.944  -0.150   0.039  1.00  0.00    -0.047 C ",
    "ATOM     10  H   UNL     1       2.124   0.570  -0.765  1.00  0.00    +0.027 H ",
    "ATOM     11  H   UNL     1       2.460   0.205   0.936  1.00  0.00    +0.027 H ",
    "ATOM     12  H   UNL     1       2.383  -1.107  -0.255  1.00  0.00    +0.027 H ",
    "ENDBRANCH   2   9",
    "TORSDOF 2",
)
MACROCYCLE_LINES = (
    "REMARK SMILES C1CCCCCCCCCCC1",
    "REMARK SMILES IDX 6 1 5 2 4 3 3 4 2 5 1 6 12 7 11 8 10 9 9 10 8 11 7 12",
    "REMARK H PARENT",
    "REMARK INDEX MAP 1 1 2 2 3 3 4 4 5 5 6 6 7 7 8 8 9 9 10 10 11 11 12 12",
    "ROOT",
    "ATOM      1  C   UNL     1       0.780   1.817   0.486  1.00  0.00    +0.000 C ",
    "ATOM      2  C   UNL     1       2.162   1.333   0.430  1.00  0.00    +0.000 C ",
    "ATOM      3  C   UNL     1       2.668   0.122  -0.133  1.00  0.00    +0.000 C ",
    "ATOM      4  C   UNL     1       2.461  -1.283   0.096  1.00  0.00    +0.000 C ",
    "ATOM      5  C   UNL     1       1.139  -1.885  -0.253  1.00  0.00    +0.000 C ",
    "ATOM      6  C   UNL     1      -0.035  -1.565   0.595  1.00  0.00    +0.000 C ",
    "ATOM      7  C   UNL     1      -1.369  -2.027  -0.021  1.00  0.00    +0.000 C ",
    "ATOM      8  C   UNL     1      -2.516  -1.355   0.724  1.00  0.00    +0.000 C ",
    "ATOM      9  C   UNL     1      -2.217   0.184   0.724  1.00  0.00    +0.000 C ",
    "ATOM     10  C   UNL     1      -2.070   0.741  -0.617  1.00  0.00    +0.000 C ",
    "ATOM     11  C   UNL     1      -1.377   2.017  -0.913  1.00  0.00    +0.000 C ",
    "ATOM     12  C   UNL     1       0.112   1.911  -0.841  1.00  0.00    +0.000 C ",
    "ENDROOT",
    "TORSDOF 0",
)

ETHANOL_H = "\n".join(ETHANOL_H_LINES)
ETHANOL_ALL = "\n".join(ETHANOL_ALL_LINES)
ETHANOL_HD = "\n".join(ETHANOL_HD_LINES)
LACTATE = "\n".join(LACTATE_LINES)
PHENOL = "\n".join(PHENOL_LINES)
FLUORO = "\n".join(FLUORO_LINES)
BUTENE = "\n".join(BUTENE_LINES)
MACROCYCLE = "\n".join(MACROCYCLE_LINES)

#: The rigid macrocycle with its REMARK SMILES IDX and REMARK INDEX MAP pairs wrapped over
#: two lines each, the way Meeko wraps long pair records with the same prefix.
WRAPPED = "\n".join(
    (
        "REMARK SMILES C1CCCCCCCCCCC1",
        "REMARK SMILES IDX 6 1 5 2 4 3 3 4 2 5 1 6",
        "REMARK SMILES IDX 12 7 11 8 10 9 9 10 8 11 7 12",
        "REMARK H PARENT",
        "REMARK INDEX MAP 1 1 2 2 3 3 4 4 5 5 6 6",
        "REMARK INDEX MAP 7 7 8 8 9 9 10 10 11 11 12 12",
        *MACROCYCLE_LINES[4:],
    )
)

#: Ethanol with a Flexibility Score REMARK and a TORSDOF that differs from the branch
#: count: the macrocycle flexibility model supplies the original torsion count, which the
#: bytes alone cannot verify, so the rebuild records it with a note instead of failing.
FLEXIBILITY = ETHANOL_H.replace(
    "REMARK INDEX MAP 1 1 2 2 3 3 9 4",
    "REMARK Flexibility Score:   27.500\nREMARK INDEX MAP 1 1 2 2 3 3 9 4",
    1,
).replace("TORSDOF 1", "TORSDOF 3", 1)

VALID_TEXTS = (
    ETHANOL_H,
    ETHANOL_ALL,
    ETHANOL_HD,
    LACTATE,
    PHENOL,
    FLUORO,
    BUTENE,
    MACROCYCLE,
    WRAPPED,
    FLEXIBILITY,
)


def _data(text: str) -> bytes:
    return text.encode("ascii")


# --- mutated negative texts ---------------------------------------------------------------------
NO_SMILES = ETHANOL_H.replace("REMARK SMILES CCO\n", "", 1)
NO_IDX = ETHANOL_H.replace("REMARK SMILES IDX 1 1 2 2 3 3\n", "", 1)
NO_H_PARENT = ETHANOL_H.replace("REMARK H PARENT 3 4\n", "", 1)
NO_REMARKS = "\n".join(ETHANOL_H_LINES[4:])
WRONG_SMILES = ETHANOL_H.replace("REMARK SMILES CCO", "REMARK SMILES CCC", 1)
SWAPPED_IDX = ETHANOL_H.replace("REMARK SMILES IDX 1 1 2 2 3 3", "REMARK SMILES IDX 1 2 2 1 3 3", 1)
HP_CHILD_HEAVY = ETHANOL_H.replace("REMARK H PARENT 3 4", "REMARK H PARENT 3 3", 1)
HP_PARENT_OUTSIDE = ETHANOL_H.replace("REMARK H PARENT 3 4", "REMARK H PARENT 9 4", 1)
DUPLICATE_SERIAL = ETHANOL_H.replace(
    "REMARK SMILES IDX 1 1 2 2 3 3", "REMARK SMILES IDX 1 1 2 2 3 2", 1
)
TOO_MANY_CHILDREN = ETHANOL_ALL.replace("1 7 3 9", "1 7 2 9", 1)
BRANCH_NOT_BONDED = ETHANOL_H.replace("\nBRANCH   2   3\n", "\nBRANCH   1   3\n", 1).replace(
    "\nENDBRANCH   2   3\n", "\nENDBRANCH   1   3\n", 1
)
PSEUDO_CG = ETHANOL_H.replace("    +0.210 HD", "    +0.210 CG", 1)
PSEUDO_G0 = ETHANOL_H.replace("    +0.210 HD", "    +0.210 G0", 1)
UNKNOWN_TYPE = ETHANOL_H.replace("    -0.397 OA", "    -0.397 Q ", 1)
SHIFTED_COORD = ETHANOL_H.replace("       1.500   0.035", "      1.500   0.035", 1)
NO_TORSDOF = ETHANOL_H.rsplit("\n", 1)[0]
REMARK_LATE = ETHANOL_H.replace("\nENDROOT\n", "\nENDROOT\nREMARK SMILES CCO\n", 1)
SMILES_TWICE = ETHANOL_H.replace("REMARK SMILES CCO\n", "REMARK SMILES CCO\nREMARK SMILES CCO\n", 1)
BAD_SMILES = ETHANOL_H.replace("REMARK SMILES CCO", "REMARK SMILES C1CC", 1)
ODD_TOKENS = ETHANOL_H.replace("REMARK SMILES IDX 1 1 2 2 3 3", "REMARK SMILES IDX 1 1 2 2 3", 1)
BIG_TOKEN = ETHANOL_H.replace(
    "REMARK SMILES IDX 1 1 2 2 3 3",
    "REMARK SMILES IDX 1 1 2 2 3 1234567890123456789012345678901234567890",
    1,
)
CRLF = ETHANOL_H.replace("\n", "\r\n")
NON_ASCII = ETHANOL_H.replace("UNL", "UNLä", 1).encode("utf-8")
RANDOM_ASCII = b"junk data here\nROOT\nTORSDOF 2"
TORSDOF_5000 = ETHANOL_H.replace("TORSDOF 1", "TORSDOF " + "9" * 5000, 1)


def _mirror_z(text: str) -> str:
    """Negate the z coordinate of every ATOM line, keeping the 8.3f column formatting."""
    lines = []
    for line in text.split("\n"):
        if line.startswith("ATOM "):
            line = line[:46] + format(-float(line[46:54]), "8.3f") + line[54:]
        lines.append(line)
    return "\n".join(lines)


MIRROR_FLUORO = _mirror_z(FLUORO)


# --- helpers -------------------------------------------------------------------------------------
def _atom_columns(text: str) -> list[tuple[float, float, float]]:
    return [
        (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        for line in text.split("\n")
        if line.startswith("ATOM ")
    ]


def _bond_rows(rebuilt: LigandRebuild) -> list[tuple[int, int, str]]:
    return [
        (bond["atom_1"], bond["atom_2"], bond["bond_type"])
        for bond in rebuilt.record["molecule"]["bonds"]
    ]


def _tree(rebuilt: LigandRebuild) -> tuple[list[int], list[tuple[int, int, list[int]]], int]:
    tree = rebuilt.record["structure"]["torsion_tree"]
    return (
        tree["root"],
        [(branch["parent"], branch["first"], branch["atoms"]) for branch in tree["branches"]],
        tree["torsdof"],
    )


#: name, text, smiles, (heavy, hydrogen, retained_polar, retained_nonpolar, merged,
#: bond_count), (formal_charge, partial_charge_sum), bonds, stereo elements, torsion tree
REBUILT_CASES = (
    (
        "ethanol with a retained polar hydrogen",
        ETHANOL_H,
        "CCO",
        (3, 1, 1, 0, 5, 3),
        (0, -0.001),
        ((0, 1, "single"), (1, 2, "single"), (2, 3, "single")),
        (),
        ([0, 1], [(1, 2, [2, 3])], 1),
    ),
    (
        "ethanol with all hydrogens retained",
        ETHANOL_ALL,
        "CCO",
        (3, 6, 1, 5, 0, 8),
        (0, -0.002),
        (
            (0, 1, "single"),
            (0, 2, "single"),
            (0, 3, "single"),
            (0, 7, "single"),
            (3, 4, "single"),
            (3, 5, "single"),
            (3, 6, "single"),
            (7, 8, "single"),
        ),
        (),
        ([0, 1, 2], [(0, 3, [3, 4, 5, 6]), (0, 7, [7, 8])], 2),
    ),
    (
        "phenol with aromatic bonds and A types",
        PHENOL,
        "Oc1ccccc1",
        (7, 1, 1, 0, 5, 8),
        (0, 0.0),
        (
            (0, 1, "single"),
            (0, 2, "single"),
            (2, 3, "aromatic"),
            (2, 6, "aromatic"),
            (3, 4, "aromatic"),
            (4, 5, "aromatic"),
            (5, 7, "aromatic"),
            (6, 7, "aromatic"),
        ),
        (),
        ([0, 1], [(0, 2, [2, 3, 4, 5, 6, 7])], 1),
    ),
    (
        "fluoroethanol with a declared chiral centre",
        FLUORO,
        "C[C@@H](O)F",
        (4, 5, 1, 4, 0, 8),
        (0, 0.001),
        (
            (0, 1, "single"),
            (0, 2, "single"),
            (0, 3, "single"),
            (0, 7, "single"),
            (3, 4, "single"),
            (3, 5, "single"),
            (3, 6, "single"),
            (7, 8, "single"),
        ),
        ({"kind": "atom", "atoms": [0], "declared": "S", "perceived": "S"},),
        ([0, 1, 2], [(0, 3, [3, 4, 5, 6]), (0, 7, [7, 8])], 2),
    ),
    (
        "butene with a STEREOE double bond",
        BUTENE,
        "C/C=C/C",
        (4, 8, 0, 8, 0, 11),
        (0, -0.002),
        (
            (0, 1, "double"),
            (0, 2, "single"),
            (0, 4, "single"),
            (1, 3, "single"),
            (1, 8, "single"),
            (4, 5, "single"),
            (4, 6, "single"),
            (4, 7, "single"),
            (8, 9, "single"),
            (8, 10, "single"),
            (8, 11, "single"),
        ),
        ({"kind": "bond", "atoms": [0, 1], "declared": "STEREOE", "perceived": "STEREOE"},),
        ([0, 1, 2, 3], [(0, 4, [4, 5, 6, 7]), (1, 8, [8, 9, 10, 11])], 2),
    ),
    (
        "the control lactate with a formal charge of -1",
        LACTATE,
        "C[C@H](O)C(=O)[O-]",
        (6, 1, 1, 0, 4, 6),
        (-1, -0.998),
        (
            (0, 1, "single"),
            (1, 2, "single"),
            (1, 4, "single"),
            (2, 3, "single"),
            (4, 5, "double"),
            (4, 6, "single"),
        ),
        ({"kind": "atom", "atoms": [1], "declared": "S", "perceived": "S"},),
        ([0, 1], [(1, 2, [2, 3]), (1, 4, [4, 5, 6])], 2),
    ),
    (
        "the rigid macrocycle without retained hydrogens",
        MACROCYCLE,
        "C1CCCCCCCCCCC1",
        (12, 0, 0, 0, 24, 12),
        (0, 0.0),
        (
            (0, 1, "single"),
            (0, 11, "single"),
            (1, 2, "single"),
            (2, 3, "single"),
            (3, 4, "single"),
            (4, 5, "single"),
            (5, 6, "single"),
            (6, 7, "single"),
            (7, 8, "single"),
            (8, 9, "single"),
            (9, 10, "single"),
            (10, 11, "single"),
        ),
        (),
        (list(range(12)), [], 0),
    ),
)

#: name, bytes, reason codes, note fragment
FAILED_CASES = (
    ("wrong smiles molecule", WRONG_SMILES, ("pdbqt_reconstruction_mismatch",), "element C"),
    (
        "swapped smiles idx serials",
        SWAPPED_IDX,
        ("pdbqt_reconstruction_mismatch",),
        "BRANCH 2 3: parent atom 1 is not bonded to the first branch atom 2",
    ),
    (
        "h parent child on a heavy atom",
        HP_CHILD_HEAVY,
        ("pdbqt_reconstruction_mismatch",),
        "not hydrogen-typed",
    ),
    (
        "h parent parent outside the smiles",
        HP_PARENT_OUTSIDE,
        ("pdbqt_reconstruction_mismatch",),
        "parent SMILES atom index(es) [9] outside 1..3",
    ),
    (
        "duplicate smiles idx serial",
        DUPLICATE_SERIAL,
        ("pdbqt_reconstruction_mismatch",),
        "duplicate PDBQT serial(s) [2]",
    ),
    (
        "too many retained children for the parent",
        TOO_MANY_CHILDREN,
        ("pdbqt_reconstruction_mismatch",),
        "retained hydrogen(s) but the REMARK SMILES counts only 2",
    ),
    (
        "branch parent not bonded to the first branch atom",
        BRANCH_NOT_BONDED,
        ("pdbqt_reconstruction_mismatch",),
        "BRANCH 1 3: parent atom 0 is not bonded to the first branch atom 2",
    ),
    (
        "pseudo atom type CG",
        PSEUDO_CG,
        ("unsupported_pseudoatom",),
        "atom 3 (line 11): unsupported pseudo atom type 'CG'",
    ),
    (
        "pseudo atom type G0",
        PSEUDO_G0,
        ("unsupported_pseudoatom",),
        "atom 3 (line 11): unsupported pseudo atom type 'G0'",
    ),
    (
        "unknown atom type",
        UNKNOWN_TYPE,
        ("pdbqt_reconstruction_mismatch",),
        "atom 2 (line 10): unknown AD4 atom type 'Q'",
    ),
    ("malformed atom line", SHIFTED_COORD, ("pdbqt_reconstruction_mismatch",), "78 columns"),
    (
        "truncated text without torsdof",
        NO_TORSDOF,
        ("pdbqt_reconstruction_mismatch",),
        "is not the required final 'TORSDOF <integer>' line",
    ),
    (
        "remark after the structure began",
        REMARK_LATE,
        ("pdbqt_reconstruction_mismatch",),
        "REMARK appears after the structure records began",
    ),
    (
        "smiles present twice",
        SMILES_TWICE,
        ("pdbqt_reconstruction_mismatch",),
        "must appear exactly once, found 2 lines",
    ),
    (
        "unparseable smiles",
        BAD_SMILES,
        ("pdbqt_reconstruction_mismatch",),
        "the value is not a SMILES the toolkit can parse",
    ),
    (
        "odd remark tokens",
        ODD_TOKENS,
        ("pdbqt_reconstruction_mismatch",),
        "not a sequence of integer pairs",
    ),
    (
        "oversized remark token",
        BIG_TOKEN,
        ("pdbqt_reconstruction_mismatch",),
        "is not an integer of at most 15 digits",
    ),
    ("crlf text", CRLF, ("pdbqt_reconstruction_mismatch",), "carriage return"),
    ("non-ascii bytes", NON_ASCII, ("pdbqt_reconstruction_mismatch",), "not ASCII"),
    ("empty bytes", b"", ("pdbqt_reconstruction_mismatch",), "no lines"),
    ("random ascii bytes", RANDOM_ASCII, ("pdbqt_reconstruction_mismatch",), "is not 'ROOT'"),
    (
        "5000-digit torsdof",
        TORSDOF_5000,
        ("pdbqt_reconstruction_mismatch",),
        "is not the required final 'TORSDOF <integer>' line",
    ),
    (
        "mirrored chiral coordinates",
        MIRROR_FLUORO,
        ("stereo_conflict",),
        "stereo conflict at atom 0: REMARK declares S, the coordinates give R",
    ),
)

INSUFFICIENT_CASES = (
    ("missing remark smiles", NO_SMILES, "REMARK SMILES: no REMARK SMILES line"),
    (
        "missing smiles idx record",
        NO_IDX,
        "REMARK SMILES IDX: missing or carries no atom pair",
    ),
    (
        "missing h parent while a hydrogen is uncovered",
        NO_H_PARENT,
        "REMARK H PARENT: missing while 1 PDBQT atom(s) are not covered",
    ),
    ("bare pdbqt without remarks", NO_REMARKS, "REMARK SMILES: no REMARK SMILES line"),
)


def _good_records() -> tuple[dict, dict, dict]:
    """One schema-valid example per status, built by the library itself."""
    return (
        rebuild_ligand_from_pdbqt(_data(ETHANOL_H)).record,
        rebuild_ligand_from_pdbqt(_data(PSEUDO_CG)).record,
        rebuild_ligand_from_pdbqt(_data(NO_SMILES)).record,
    )


def _at(record: dict, path: tuple, value):
    out = copy.deepcopy(record)
    node = out
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    return out


def _without(record: dict, path: tuple):
    out = copy.deepcopy(record)
    node = out
    for key in path[:-1]:
        node = node[key]
    del node[path[-1]]
    return out


def _schema_problems(instance) -> list[str]:
    validator = Draft202012Validator(load_schema(REBUILD))
    return [error.message for error in validator.iter_errors(instance)]


def _fails_at(instance, path: tuple) -> bool:
    validator = Draft202012Validator(load_schema(REBUILD))
    return any(tuple(error.absolute_path) == path for error in validator.iter_errors(instance))


# --- positive tests -------------------------------------------------------------------------------
@pytest.mark.parametrize(
    ("name", "text", "smiles", "counts", "charges", "bonds", "stereo", "tree"),
    REBUILT_CASES,
)
def test_rebuilt_cases(name, text, smiles, counts, charges, bonds, stereo, tree):
    rebuilt = rebuild_ligand_from_pdbqt(_data(text))
    assert rebuilt.status == STATUS_REBUILT
    assert rebuilt.reason_codes == ()
    assert rebuilt.record["status"] == STATUS_REBUILT
    assert rebuild_record_problems(rebuilt.record) == []
    molecule = rebuilt.record["molecule"]
    assert molecule["smiles"] == smiles
    assert (
        molecule["heavy_atoms"],
        molecule["hydrogen_atoms"],
        molecule["retained_polar_hydrogens"],
        molecule["retained_nonpolar_hydrogens"],
        molecule["merged_hydrogens"],
        molecule["bond_count"],
    ) == counts
    assert molecule["formal_charge"] == charges[0]
    assert molecule["partial_charge_sum"] == charges[1]
    assert _bond_rows(rebuilt) == list(bonds)
    assert molecule["stereo_elements"] == list(stereo)
    assert _tree(rebuilt) == (tree[0], [(b[0], b[1], b[2]) for b in tree[1]], tree[2])
    assert rebuilt.record["structure"] is not None
    assert rebuilt.molecule is not None
    assert rebuilt.molecule.GetNumConformers() == 1
    assert rebuilt.molecule.GetConformer().Is3D()
    assert chem.canonical_smiles(rebuilt.molecule) == smiles


@pytest.mark.parametrize(
    ("name", "text", "smiles", "counts", "charges", "bonds", "stereo", "tree"),
    REBUILT_CASES,
)
def test_molecule_coordinates_equal_the_atom_columns(
    name, text, smiles, counts, charges, bonds, stereo, tree
):
    rebuilt = rebuild_ligand_from_pdbqt(_data(text))
    conformer = rebuilt.molecule.GetConformer()
    assert conformer.GetNumAtoms() == len(_atom_columns(text))
    for index, (x, y, z) in enumerate(_atom_columns(text)):
        point = conformer.GetAtomPosition(index)
        assert (point.x, point.y, point.z) == (x, y, z)


@pytest.mark.parametrize(
    ("name", "text", "smiles", "counts", "charges", "bonds", "stereo", "tree"),
    REBUILT_CASES,
)
def test_rebuild_is_deterministic(name, text, smiles, counts, charges, bonds, stereo, tree):
    first = rebuild_ligand_from_pdbqt(_data(text))
    second = rebuild_ligand_from_pdbqt(_data(text))
    assert first.record == second.record
    assert first.notes == second.notes
    assert first.reason_codes == second.reason_codes
    assert first.sha256 == second.sha256
    assert chem.canonical_smiles(first.molecule) == chem.canonical_smiles(second.molecule)


def test_wrapped_pair_records_rebuild_like_the_unwrapped_text():
    rebuilt = rebuild_ligand_from_pdbqt(_data(WRAPPED))
    assert rebuilt.status == STATUS_REBUILT
    assert rebuild_record_problems(rebuilt.record) == []
    remarks = rebuilt.record["remarks"]
    assert remarks["smiles_idx_present"] is True
    assert remarks["smiles_idx_pairs"] == 12
    assert remarks["h_parent_present"] is True
    assert remarks["h_parent_pairs"] == 0
    assert remarks["index_map_present"] is True
    assert _tree(rebuilt) == (list(range(12)), [], 0)
    assert rebuilt.record["molecule"]["smiles"] == "C1CCCCCCCCCCC1"


def test_flexibility_score_torsdof_is_recorded_with_a_note():
    rebuilt = rebuild_ligand_from_pdbqt(_data(FLEXIBILITY))
    assert rebuilt.status == STATUS_REBUILT
    assert rebuilt.reason_codes == ()
    assert rebuild_record_problems(rebuilt.record) == []
    assert rebuilt.record["structure"]["torsion_tree"]["torsdof"] == 3
    assert len(rebuilt.record["structure"]["torsion_tree"]["branches"]) == 1
    assert any("Flexibility Score" in note for note in rebuilt.notes)
    assert rebuilt.record["molecule"]["smiles"] == "CCO"


def test_atom_rows_carry_type_aromatic_and_hydrogen_bookkeeping():
    rebuilt = rebuild_ligand_from_pdbqt(_data(ETHANOL_H))
    rows = rebuilt.record["molecule"]["atoms"]
    assert [
        (
            row["pdbqt_atom_index"],
            row["element"],
            row["ad4_atom_type"],
            row["retained_hydrogens"],
            row["merged_hydrogens"],
        )
        for row in rows
    ] == [
        (0, "C", "C", 0, 3),
        (1, "C", "C", 0, 2),
        (2, "O", "OA", 1, 0),
        (3, "H", "HD", 0, 0),
    ]
    phenol = rebuild_ligand_from_pdbqt(_data(PHENOL))
    aromatic = [
        (row["pdbqt_atom_index"], row["aromatic"]) for row in phenol.record["molecule"]["atoms"]
    ]
    assert aromatic == [(0, False), (1, False)] + [(index, True) for index in range(2, 8)]
    all_h = rebuild_ligand_from_pdbqt(_data(ETHANOL_ALL))
    nonpolar = [
        row["ad4_atom_type"]
        for row in all_h.record["molecule"]["atoms"]
        if row["element"] == "H" and row["ad4_atom_type"] not in ("HD", "HS")
    ]
    assert nonpolar == ["H"] * 5


def test_remarks_facts_match_the_meeko_records():
    rebuilt = rebuild_ligand_from_pdbqt(_data(ETHANOL_H))
    assert rebuilt.record["remarks"] == {
        "smiles_present": True,
        "smiles_idx_present": True,
        "h_parent_present": True,
        "index_map_present": True,
        "smiles": "CCO",
        "smiles_atom_count": 3,
        "smiles_idx_pairs": 3,
        "h_parent_pairs": 1,
    }


def test_literals_are_byte_exact_meeko_texts():
    for text in VALID_TEXTS:
        for line in text.split("\n"):
            if line.startswith("ATOM "):
                assert len(line) == 79, line
                serial = int(line[6:11])
                assert format(serial, "5d") == line[6:11]
                assert format(float(line[30:38]), "8.3f") == line[30:38]
                assert format(float(line[68:76]), "+8.3f") == line[68:76]


# --- independence from preparation evidence -------------------------------------------------------
FORBIDDEN_NAMES = (
    "molecule_from_sdf",
    "sdf_bytes",
    "read_setup_facts",
    "build_atom_mapping",
    "AtomMapping",
)


def test_source_never_references_preparation_evidence():
    source = inspect.getsource(rebuild_module)
    for name in FORBIDDEN_NAMES:
        assert name not in source, name


def test_module_namespace_never_carries_preparation_evidence():
    for name in FORBIDDEN_NAMES:
        assert name not in dir(rebuild_module), name


def test_rebuild_never_touches_preparation_evidence(monkeypatch):
    from rnp.docking import mapping as mapping_module
    from rnp.docking import pdbqt as pdbqt_module

    def _refuse(*_args, **_kwargs):
        raise AssertionError("the rebuild must not read preparation evidence")

    monkeypatch.setattr(rebuild_module.chem, "molecule_from_sdf", _refuse)
    monkeypatch.setattr(pdbqt_module, "read_setup_facts", _refuse)
    monkeypatch.setattr(mapping_module, "build_atom_mapping", _refuse)
    for text in (ETHANOL_H, FLUORO, PHENOL, BUTENE, MACROCYCLE):
        rebuilt = rebuild_ligand_from_pdbqt(_data(text))
        assert rebuilt.status == STATUS_REBUILT
        assert rebuild_record_problems(rebuilt.record) == []


@pytest.mark.parametrize("value", ("ROOT\nTORSDOF 0", bytearray(b"ROOT"), None, 7))
def test_only_bytes_is_accepted(value):
    with pytest.raises(InputError) as error:
        rebuild_ligand_from_pdbqt(value)
    assert "pdbqt" in error.value.message
    assert any("pdbqt" in detail for detail in error.value.details)


def test_missing_rdkit_raises_chem_unavailable(monkeypatch):
    from rnp.structures.chem import ChemUnavailable

    def _missing():
        raise ChemUnavailable()

    monkeypatch.setattr(rebuild_module.chem, "toolkit_version", _missing)
    with pytest.raises(ChemUnavailable):
        rebuild_ligand_from_pdbqt(_data(ETHANOL_H))


# --- negative corpus ------------------------------------------------------------------------------
@pytest.mark.parametrize(
    ("name", "data", "reason_codes", "note_fragment"),
    FAILED_CASES,
    ids=[case[0] for case in FAILED_CASES],
)
def test_failed_cases(name, data, reason_codes, note_fragment):
    rebuilt = rebuild_ligand_from_pdbqt(data if isinstance(data, bytes) else _data(data))
    assert rebuilt.status == STATUS_FAILED
    assert rebuilt.reason_codes == reason_codes
    assert rebuilt.molecule is None
    assert rebuilt.record["molecule"] is None
    assert rebuild_record_problems(rebuilt.record) == []
    assert any(note_fragment in note for note in rebuilt.notes)


@pytest.mark.parametrize(
    ("name", "data", "note_fragment"),
    INSUFFICIENT_CASES,
    ids=[case[0] for case in INSUFFICIENT_CASES],
)
def test_insufficient_cases(name, data, note_fragment):
    rebuilt = rebuild_ligand_from_pdbqt(data if isinstance(data, bytes) else _data(data))
    assert rebuilt.status == STATUS_INSUFFICIENT_INFORMATION
    assert rebuilt.reason_codes == ("missing_pdbqt_remark",)
    assert rebuilt.molecule is None
    assert rebuilt.record["molecule"] is None
    assert rebuilt.record["structure"] is not None
    assert rebuild_record_problems(rebuilt.record) == []
    assert any(note_fragment in note for note in rebuilt.notes)
    remarks = rebuilt.record["remarks"]
    assert not (
        remarks["smiles_present"] and remarks["smiles_idx_present"] and remarks["h_parent_present"]
    )


def test_stereo_conflict_is_the_only_reason_code():
    rebuilt = rebuild_ligand_from_pdbqt(_data(MIRROR_FLUORO))
    assert rebuilt.status == STATUS_FAILED
    assert rebuilt.reason_codes == ("stereo_conflict",)
    assert len(rebuilt.notes) == 1


# --- reader agreement with the writer-side parser -------------------------------------------------
def test_own_reader_agrees_with_the_writer_parser_on_valid_literals():
    for text in VALID_TEXTS:
        if "Flexibility Score" in text:
            continue
        _raw, read = rebuild_module._read_text(text)
        writer_atoms, writer_torsdof = _parse_structure(text, macrocycle=None)
        assert [(atom.serial, atom.atom_type) for atom in read.atoms] == list(writer_atoms)
        assert read.torsdof == writer_torsdof


def test_writer_parser_rejects_the_flexibility_literal_the_rebuild_accepts():
    with pytest.raises(_InvalidStructure):
        _parse_structure(FLEXIBILITY, macrocycle=None)
    rebuilt = rebuild_ligand_from_pdbqt(_data(FLEXIBILITY))
    assert rebuilt.status == STATUS_REBUILT


MALFORMED_ATOM_CASES = (
    ("78 columns", SHIFTED_COORD),
    ("serial is not the position", ETHANOL_H.replace("\nATOM      3  O", "\nATOM      5  O", 1)),
    ("non-numeric coordinate", ETHANOL_H.replace("   1.500", "   1.5X0", 1)),
    ("coordinate does not reproduce", ETHANOL_H.replace("  -0.764  1.00", " -0.7640  1.00", 1)),
    ("empty type column", ETHANOL_H.replace("    -0.397 OA", "    -0.397   ", 1)),
    ("mis-justified type column", ETHANOL_H.replace("    -0.397 OA", "    -0.397  A", 1)),
)


@pytest.mark.parametrize(
    ("name", "text"),
    MALFORMED_ATOM_CASES,
    ids=[case[0] for case in MALFORMED_ATOM_CASES],
)
def test_both_readers_reject_the_same_malformed_atom_lines(name, text):
    with pytest.raises(_InvalidStructure):
        _parse_structure(text, macrocycle=None)
    rebuilt = rebuild_ligand_from_pdbqt(_data(text))
    assert rebuilt.status == STATUS_FAILED
    assert rebuilt.reason_codes == ("pdbqt_reconstruction_mismatch",)
    assert rebuilt.record["structure"] is None


# --- schema examples ------------------------------------------------------------------------------
def test_good_example_per_status_passes_the_schema():
    rebuilt, failed, insufficient = _good_records()
    assert _schema_problems(rebuilt) == []
    assert _schema_problems(failed) == []
    assert _schema_problems(insufficient) == []
    assert rebuilt["status"] == STATUS_REBUILT
    assert failed["status"] == STATUS_FAILED
    assert insufficient["status"] == STATUS_INSUFFICIENT_INFORMATION


def test_bad_rebuilt_examples_fail_the_schema():
    rebuilt, _failed, _insufficient = _good_records()
    missing_notes = _schema_problems(_without(rebuilt, ("notes",)))
    assert any("notes" in message for message in missing_notes)
    assert _fails_at(_at(rebuilt, ("molecule", "smiles"), "CC O"), ("molecule", "smiles"))
    assert _fails_at(_at(rebuilt, ("reason_codes",), ["missing_pdbqt_remark"]), ("reason_codes",))
    assert _fails_at(_at(rebuilt, ("pdbqt_sha256",), "nothex"), ("pdbqt_sha256",))


def test_bad_failed_examples_fail_the_schema():
    _rebuilt, failed, _insufficient = _good_records()
    assert _fails_at(_at(failed, ("molecule",), {}), ("molecule",))
    assert _fails_at(_at(failed, ("reason_codes",), []), ("reason_codes",))
    assert _fails_at(_at(failed, ("reason_codes",), ["missing_pdbqt_remark"]), ("reason_codes", 0))


def test_bad_insufficient_examples_fail_the_schema():
    _rebuilt, _failed, insufficient = _good_records()
    assert _fails_at(_at(insufficient, ("reason_codes",), ["stereo_conflict"]), ("reason_codes",))
    assert _fails_at(_at(insufficient, ("structure",), None), ("structure",))
    remarks = copy.deepcopy(insufficient["remarks"])
    remarks["smiles_present"] = True
    remarks["smiles_idx_present"] = True
    remarks["h_parent_present"] = True
    assert _fails_at(_at(insufficient, ("remarks",), remarks), ("remarks",))


def test_rebuild_record_problems_reports_broken_reports():
    rebuilt, _failed, _insufficient = _good_records()
    assert rebuild_record_problems(_at(rebuilt, ("molecule", "bond_count"), 99)) != []
    assert rebuild_record_problems(_at(rebuilt, ("molecule", "formal_charge"), 5)) != []
    assert rebuild_record_problems(_without(rebuilt, ("molecule", "bonds"))) != []
    broken_tree = copy.deepcopy(rebuilt["structure"])
    broken_tree["torsion_tree"]["branches"][0]["first"] = 0
    problems = rebuild_record_problems(_at(rebuilt, ("structure",), broken_tree))
    assert any("branches[0].first" in problem for problem in problems)


# --- main-agent review round: untrusted REMARK indices, explicit hydrogens, damaged keywords ---
#: A hydrogen the REMARK SMILES writes as a separate atom, the way Meeko keeps ``[H]`` for
#: stereo imines and isotopic hydrogens; it is listed in REMARK SMILES IDX like any other
#: SMILES atom and bonds to a nitrogen, so its AD4 type is HD.
IMINE_LINES = (
    "REMARK SMILES [H]N=C(C)C",
    "REMARK SMILES IDX 1 1 2 2 3 3 4 4 5 5",
    "REMARK H PARENT",
    "REMARK INDEX MAP 1 1 2 2 3 3 4 4 5 5",
    "ROOT",
    "ATOM      1  H   UNL     1      -1.085   1.787  -0.816  1.00  0.00    +0.187 HD",
    "ATOM      2  N   UNL     1      -0.140   1.407  -0.935  1.00  0.00    -0.310 NA",
    "ATOM      3  C   UNL     1       0.020   0.328  -0.240  1.00  0.00    +0.003 C ",
    "ATOM      4  C   UNL     1      -1.080  -0.242   0.612  1.00  0.00    +0.060 C ",
    "ATOM      5  C   UNL     1       1.339  -0.392  -0.271  1.00  0.00    +0.060 C ",
    "ENDROOT",
    "TORSDOF 0",
)
IMINE = "\n".join(IMINE_LINES)

#: The long-chain sample (twenty heavy atoms, all hydrogens merged) under the default merge
#: setting: a byte-exact Meeko text whose torsion tree nests branches several levels deep, so
#: it tells BRANCH-line order from ENDBRANCH closing order.
LONG_CHAIN_LINES = (
    "REMARK SMILES CCCCCCCCCCCC(=O)OCCCCCC",
    "REMARK SMILES IDX 10 1 9 2 8 3 7 4 6 5 5 6 4 7 3 8 2 9 1 10 11 11 12 12 13 13",
    "REMARK SMILES IDX 14 14 15 15 16 16 17 17 18 18 19 19 20 20",
    "REMARK H PARENT",
    "REMARK INDEX MAP 10 1 9 2 8 3 7 4 6 5 5 6 4 7 3 8 2 9 1 10 11 11 12 12 13 13",
    "REMARK INDEX MAP 14 14 15 15 16 16 17 17 18 18 19 19 20 20",
    "ROOT",
    "ATOM      1  C   UNL     1       0.047  -1.920   0.505  1.00  0.00    +0.012 C ",
    "ENDROOT",
    "BRANCH   1   2",
    "ATOM      2  C   UNL     1       1.349  -2.175   1.188  1.00  0.00    +0.001 C ",
    "BRANCH   2   3",
    "ATOM      3  C   UNL     1       2.257  -0.981   1.088  1.00  0.00    +0.000 C ",
    "BRANCH   3   4",
    "ATOM      4  C   UNL     1       2.504  -0.684  -0.368  1.00  0.00    +0.000 C ",
    "BRANCH   4   5",
    "ATOM      5  C   UNL     1       3.407   0.486  -0.562  1.00  0.00    +0.000 C ",
    "BRANCH   5   6",
    "ATOM      6  C   UNL     1       4.739   0.240   0.061  1.00  0.00    -0.000 C ",
    "BRANCH   6   7",
    "ATOM      7  C   UNL     1       5.565   1.504  -0.228  1.00  0.00    -0.000 C ",
    "BRANCH   7   8",
    "ATOM      8  C   UNL     1       6.928   1.384   0.354  1.00  0.00    -0.000 C ",
    "BRANCH   8   9",
    "ATOM      9  C   UNL     1       7.618   0.190  -0.263  1.00  0.00    -0.003 C ",
    "ATOM     10  C   UNL     1       7.672   0.439  -1.761  1.00  0.00    +0.004 C ",
    "ENDBRANCH   8   9",
    "ENDBRANCH   7   8",
    "ENDBRANCH   6   7",
    "ENDBRANCH   5   6",
    "ENDBRANCH   4   5",
    "ENDBRANCH   3   4",
    "ENDBRANCH   2   3",
    "ENDBRANCH   1   2",
    "BRANCH   1  11",
    "ATOM     11  C   UNL     1      -0.634  -0.733   1.141  1.00  0.00    +0.123 C ",
    "BRANCH  11  12",
    "ATOM     12  C   UNL     1      -1.940  -0.598   0.380  1.00  0.00    +0.305 C ",
    "ATOM     13  O   UNL     1      -1.843  -0.031  -0.732  1.00  0.00    -0.252 OA",
    "BRANCH  12  14",
    "ATOM     14  O   UNL     1      -3.102  -1.087   0.931  1.00  0.00    -0.466 OA",
    "BRANCH  14  15",
    "ATOM     15  C   UNL     1      -4.332  -0.976   0.259  1.00  0.00    +0.233 C ",
    "BRANCH  15  16",
    "ATOM     16  C   UNL     1      -4.653   0.479   0.087  1.00  0.00    +0.042 C ",
    "BRANCH  16  17",
    "ATOM     17  C   UNL     1      -5.961   0.612  -0.644  1.00  0.00    +0.003 C ",
    "BRANCH  17  18",
    "ATOM     18  C   UNL     1      -7.076  -0.025   0.140  1.00  0.00    -0.000 C ",
    "BRANCH  18  19",
    "ATOM     19  C   UNL     1      -8.335   0.213  -0.723  1.00  0.00    -0.003 C ",
    "ATOM     20  C   UNL     1      -8.502   1.706  -0.875  1.00  0.00    +0.004 C ",
    "ENDBRANCH  18  19",
    "ENDBRANCH  17  18",
    "ENDBRANCH  16  17",
    "ENDBRANCH  15  16",
    "ENDBRANCH  14  15",
    "ENDBRANCH  12  14",
    "ENDBRANCH  11  12",
    "ENDBRANCH   1  11",
    "TORSDOF 16",
)
LONG_CHAIN = "\n".join(LONG_CHAIN_LINES)

_IDX = "REMARK SMILES IDX 1 1 2 2 3 3"
#: name, text, reason codes, note fragment
REVIEW_FAILED_CASES = (
    (
        "smiles idx first column beyond the smiles",
        ETHANOL_H.replace(_IDX, "REMARK SMILES IDX 1 1 2 2 4 3", 1),
        ("pdbqt_reconstruction_mismatch",),
        "outside that range [4]",
    ),
    (
        "smiles idx first column zero",
        ETHANOL_H.replace(_IDX, "REMARK SMILES IDX 1 1 2 2 0 3", 1),
        ("pdbqt_reconstruction_mismatch",),
        "outside that range [0]",
    ),
    (
        "smiles idx first column negative",
        ETHANOL_H.replace(_IDX, "REMARK SMILES IDX 1 1 2 2 -1 3", 1),
        ("pdbqt_reconstruction_mismatch",),
        "outside that range [-1]",
    ),
    (
        "smiles idx first column 15 digits",
        ETHANOL_H.replace(_IDX, "REMARK SMILES IDX 999999999999999 1 2 2 3 3", 1),
        ("pdbqt_reconstruction_mismatch",),
        "outside that range [999999999999999]",
    ),
    (
        "smiles idx pdbqt serial negative",
        ETHANOL_H.replace(_IDX, "REMARK SMILES IDX 1 1 2 -2 3 3", 1),
        ("pdbqt_reconstruction_mismatch",),
        "PDBQT serial(s) [-2] outside",
    ),
    (
        "h parent parent zero",
        ETHANOL_H.replace("REMARK H PARENT 3 4", "REMARK H PARENT 0 4", 1),
        ("pdbqt_reconstruction_mismatch",),
        "parent SMILES atom index(es) [0] outside",
    ),
    (
        "damaged smiles idx keyword",
        ETHANOL_H.replace(_IDX, "REMARK SMILES IDXX 1 1 2 2 3 3", 1),
        ("pdbqt_reconstruction_mismatch",),
        "line 2: REMARK 'SMILES IDX' keyword is damaged",
    ),
    (
        "damaged smiles idx keyword without space",
        ETHANOL_H.replace(_IDX, "REMARK SMILES IDX1 1 1 2 2 3 3", 1),
        ("pdbqt_reconstruction_mismatch",),
        "keyword is damaged",
    ),
    (
        "duplicated smiles atom index, duplicate pair first",
        PHENOL.replace("REMARK SMILES IDX 1 1 2 3", "REMARK SMILES IDX 2 2 1 1 2 3", 1).replace(
            "REMARK H PARENT 1 2", "REMARK H PARENT", 1
        ),
        ("pdbqt_reconstruction_mismatch",),
        "duplicated [2]",
    ),
    (
        "duplicated smiles atom index, duplicate pair last",
        PHENOL.replace(
            "REMARK SMILES IDX 1 1 2 3 3 4 4 5 5 6 7 7 6 8",
            "REMARK SMILES IDX 1 1 2 3 3 4 4 5 5 6 7 7 6 8 2 2",
            1,
        ).replace("REMARK H PARENT 1 2", "REMARK H PARENT", 1),
        ("pdbqt_reconstruction_mismatch",),
        "duplicated [2]",
    ),
    (
        "explicit hydrogen typed H on a nitrogen parent",
        IMINE.replace("+0.187 HD", "+0.187 H ", 1),
        ("pdbqt_reconstruction_mismatch",),
        "disagrees with the parent element N",
    ),
    (
        "two-fragment smiles",
        ETHANOL_H.replace("REMARK SMILES CCO", "REMARK SMILES CC.O", 1),
        ("pdbqt_reconstruction_mismatch",),
        "2 separate fragments",
    ),
)


@pytest.mark.parametrize(
    ("name", "text", "reason_codes", "note_fragment"),
    REVIEW_FAILED_CASES,
    ids=[case[0] for case in REVIEW_FAILED_CASES],
)
def test_review_failed_cases_return_a_report(name, text, reason_codes, note_fragment):
    rebuilt = rebuild_ligand_from_pdbqt(_data(text))
    assert rebuilt.status == STATUS_FAILED
    assert rebuilt.reason_codes == reason_codes
    assert rebuilt.molecule is None
    assert rebuilt.record["molecule"] is None
    assert rebuild_record_problems(rebuilt.record) == []
    assert any(note_fragment in note for note in rebuilt.notes), rebuilt.notes


@pytest.mark.parametrize(
    "text",
    (
        ETHANOL_H.replace(_IDX, "REMARK SMILES IDXX 1 1 2 2 3 3", 1),
        ETHANOL_H.replace(_IDX, "REMARK SMILES IDX1 1 1 2 2 3 3", 1),
    ),
    ids=("damaged-with-X", "damaged-without-space"),
)
def test_damaged_keyword_is_not_present_and_fails(text):
    rebuilt = rebuild_ligand_from_pdbqt(_data(text))
    assert rebuilt.status == STATUS_FAILED
    assert rebuilt.reason_codes == ("pdbqt_reconstruction_mismatch",)
    assert rebuilt.record["remarks"]["smiles_idx_present"] is False
    assert rebuilt.record["remarks"]["smiles_idx_pairs"] == 0
    assert rebuilt.record["structure"] is not None


def test_explicit_hydrogen_inside_remark_smiles_rebuilds():
    rebuilt = rebuild_ligand_from_pdbqt(_data(IMINE))
    assert rebuilt.status == STATUS_REBUILT
    assert rebuilt.reason_codes == ()
    assert rebuild_record_problems(rebuilt.record) == []
    molecule = rebuilt.record["molecule"]
    assert molecule["smiles"] == "CC(C)=N"
    assert molecule["atom_count"] == 5
    assert (molecule["heavy_atoms"], molecule["hydrogen_atoms"]) == (4, 1)
    assert (molecule["retained_polar_hydrogens"], molecule["merged_hydrogens"]) == (1, 6)
    expected = [
        (0, 1, "single"),
        (1, 2, "double"),
        (2, 3, "single"),
        (2, 4, "single"),
    ]
    assert _bond_rows(rebuilt) == expected
    assert molecule["stereo_elements"] == []
    assert rebuilt.record["remarks"]["smiles_atom_count"] == 5
    assert _tree(rebuilt) == ([0, 1, 2, 3, 4], [], 0)
    rows = [
        (row["element"], row["ad4_atom_type"], row["retained_hydrogens"], row["merged_hydrogens"])
        for row in molecule["atoms"]
    ]
    assert rows == [
        ("H", "HD", 0, 0),
        ("N", "NA", 1, 0),
        ("C", "C", 0, 0),
        ("C", "C", 0, 3),
        ("C", "C", 0, 3),
    ]
    assert chem.component_count(rebuilt.molecule) == 1


def test_isotopic_explicit_hydrogen_keeps_its_isotope():
    rebuilt = rebuild_ligand_from_pdbqt(
        _data(IMINE.replace("REMARK SMILES [H]N=C(C)C", "REMARK SMILES [2H]N=C(C)C", 1))
    )
    assert rebuilt.status == STATUS_REBUILT
    assert rebuild_record_problems(rebuilt.record) == []
    assert rebuilt.record["molecule"]["atoms"][0]["element"] == "H"
    assert rebuilt.record["molecule"]["atom_count"] == 5


def test_branches_are_recorded_in_branch_line_order():
    # The nested torsion tree of the long chain: each BRANCH is listed where its
    # BRANCH line appears, with the atoms of its own rigid body.
    rebuilt = rebuild_ligand_from_pdbqt(_data(LONG_CHAIN))
    assert rebuilt.status == STATUS_REBUILT
    assert rebuild_record_problems(rebuilt.record) == []
    expected = [
        (0, 1, [1]),
        (1, 2, [2]),
        (2, 3, [3]),
        (3, 4, [4]),
        (4, 5, [5]),
        (5, 6, [6]),
        (6, 7, [7]),
        (7, 8, [8, 9]),
        (0, 10, [10]),
        (10, 11, [11, 12]),
        (11, 13, [13]),
        (13, 14, [14]),
        (14, 15, [15]),
        (15, 16, [16]),
        (16, 17, [17]),
        (17, 18, [18, 19]),
    ]
    assert _tree(rebuilt) == ([0], expected, 16)
    branch_lines = [
        (int(tokens[0]) - 1, int(tokens[1]) - 1)
        for tokens in (line.split()[1:3] for line in LONG_CHAIN_LINES if line.startswith("BRANCH"))
    ]
    recorded = _tree(rebuilt)[1]
    assert [(parent, first) for parent, first, _atoms in recorded] == branch_lines
    assert recorded != list(reversed(recorded))  # not ENDBRANCH closing order
    assert _tree(rebuild_ligand_from_pdbqt(_data(ETHANOL_ALL))) == (
        [0, 1, 2],
        [(0, 3, [3, 4, 5, 6]), (0, 7, [7, 8])],
        2,
    )


def test_record_checker_requires_retained_hydrogens_to_equal_the_bonds():
    rebuilt = rebuild_ligand_from_pdbqt(_data(ETHANOL_ALL))
    rows = rebuilt.record["molecule"]["atoms"]
    # atom 0 keeps two hydrogens, atom 1 is a hydrogen row, atom 7 (oxygen) keeps one
    assert (rows[0]["retained_hydrogens"], rows[1]["retained_hydrogens"]) == (2, 0)
    assert rows[7]["retained_hydrogens"] == 1
    assert rebuild_record_problems(copy.deepcopy(rebuilt.record)) == []
    for index, value in ((0, 0), (0, 1), (0, 3), (1, 1), (7, 0), (7, 2)):
        forged = copy.deepcopy(rebuilt.record)
        forged["molecule"]["atoms"][index]["retained_hydrogens"] = value
        problems = rebuild_record_problems(forged)
        # a heavy row is refused by the consistency check, a hydrogen row already by the schema
        assert any("retained_hydrogens" in problem for problem in problems), (index, value)
    under_reported = copy.deepcopy(rebuilt.record)
    under_reported["molecule"]["atoms"][0]["retained_hydrogens"] = 1
    problems = rebuild_record_problems(under_reported)
    assert any("atoms[0].retained_hydrogens" in problem for problem in problems), problems
