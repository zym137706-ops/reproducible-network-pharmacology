"""M3.3.2 replayable PDBQT samples: seven synthetic fixtures with observed byte hashes.

Everything here is a synthetic engineering fixture, not a G11 scientific decision: the
molecules are toy structures (ethanol, fluoroethanol, phenol, butene, a long chain, a rigid
macrocycle and the frozen control lactate), the protocol settings are the ones already used
by the M3.3.2 verification, and no sample carries unpublished or patient-derived data.

The SHA-256 values are OBSERVED CONSTANTS of the locked dock environment recorded in
``docs/project-plan.zh-CN.md`` (Linux x86_64, CPython 3.12.16, Meeko 0.9.0, RDKit
2026.9.1); they are written as literals and are never computed from the code under test.
They pin the byte-level behaviour of the ``rnp.docking.pdbqt`` adapter as a regression
record, not a scientific value: nothing here claims that a written PDBQT binds, is active
or was validated.

The M3.3.2 acceptance record listed these seven hashes only as 16-character prefixes and
did not record the exact inputs; this module reproduces those inputs so an independent
reviewer can replay every sample instead of four of seven. The hashes were re-observed on
2026-12-27 after the M3.3.2.1 fixes: the molecule handed to Meeko is now the one read back
from the recorded SD-file bytes, which changed the bytes of the two samples whose embedded
coordinates differ in the last printed SD digit -- the rigid macrocycle (old prefix
``1f8e62adcd83...``) and the control lactate (old prefix ``0a01d22d9347...``); the other
five are unchanged. The first post-fix observations were ``87c13a219871...`` for the rigid
macrocycle and ``6cc0e56828fb...`` for the control lactate; the values below were
re-observed from scratch in the locked environment and must not be trusted blindly -- an
environment change that moves a hash is a finding, not noise.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from dock_ligand_support import (
    frozen_lactate,
    ligand_protocol,
    registered_source,
    registry_row,
)

from rnp.docking.ligand import LigandPreparation, prepare_ligand

REGISTERED = "registered"
FROZEN_CONTROL = "frozen_control"


@dataclass(frozen=True)
class PdbqtSample:
    """One replayable M3.3.2 sample with its exact inputs and its observed outputs.

    ``ligand_changes`` are the keyword changes passed to ``ligand_protocol`` for
    ``preparation.ligand`` and ``meeko_changes`` are the updates applied to
    ``protocol["preparation"]["meeko"]``; both default to no change. ``smiles`` is
    ``None`` only for the frozen control, which comes from ``frozen_lactate()``. The
    ``expected_*`` fields are observed constants of the locked environment (see the
    module docstring), never derived from the code under test.
    """

    label: str
    kind: str
    smiles: str | None
    structure_id: str
    embedding_seed: int
    ligand_changes: dict[str, Any] = field(default_factory=dict)
    meeko_changes: dict[str, Any] = field(default_factory=dict)
    expected_sha256: str = "0" * 64
    expected_torsdof: int = -1
    expected_pdbqt_atoms: int = -1
    expected_sdf_atoms: int = -1
    expected_polar_hydrogens: int = -1
    expected_nonpolar_hydrogens: int = -1


SAMPLES: tuple[PdbqtSample, ...] = (
    PdbqtSample(
        label="ethanol",
        kind=REGISTERED,
        smiles="CCO",
        structure_id="STR0001",
        embedding_seed=101,
        ligand_changes={},
        meeko_changes={},
        expected_sha256="4f6d7aad8c76038734845c810cf874597df5f39024665dc545c0e2b88e95d244",
        expected_torsdof=1,
        expected_pdbqt_atoms=4,
        expected_sdf_atoms=9,
        expected_polar_hydrogens=1,
        expected_nonpolar_hydrogens=0,
    ),
    PdbqtSample(
        label="fluoroethanol",
        kind=REGISTERED,
        smiles="C[C@H](F)O",
        structure_id="STR0002",
        embedding_seed=101,
        ligand_changes={},
        meeko_changes={},
        expected_sha256="ab39759ae238864c5661c1ead377d7f8173bd6147487546090fe268fe579fc58",
        expected_torsdof=1,
        expected_pdbqt_atoms=5,
        expected_sdf_atoms=9,
        expected_polar_hydrogens=1,
        expected_nonpolar_hydrogens=0,
    ),
    PdbqtSample(
        label="phenol",
        kind=REGISTERED,
        smiles="c1ccccc1O",
        structure_id="STR0003",
        embedding_seed=101,
        ligand_changes={},
        meeko_changes={},
        expected_sha256="0760a212baffe0a65e8054b8fd33160930a0e2f64a6b2a84c020f43d9b9b335e",
        expected_torsdof=1,
        expected_pdbqt_atoms=8,
        expected_sdf_atoms=13,
        expected_polar_hydrogens=1,
        expected_nonpolar_hydrogens=0,
    ),
    PdbqtSample(
        label="butene",
        kind=REGISTERED,
        smiles="C/C=C/C",
        structure_id="STR0004",
        embedding_seed=101,
        ligand_changes={},
        meeko_changes={},
        expected_sha256="0f3906ddae745c6cbdf62d68fc005b2e2c296a7901b2ec389c0943deded32c4e",
        expected_torsdof=0,
        expected_pdbqt_atoms=4,
        expected_sdf_atoms=12,
        expected_polar_hydrogens=0,
        expected_nonpolar_hydrogens=0,
    ),
    PdbqtSample(
        label="long chain",
        kind=REGISTERED,
        smiles="CCCCCCCCCCCC(=O)OCCCCCC",
        structure_id="STR0005",
        embedding_seed=101,
        ligand_changes={"force_field_optimize": False},
        meeko_changes={},
        expected_sha256="e8e401727b5c02d7402dc7decfb35248ab6cf6fc9636be311078c8b7ae489ad7",
        expected_torsdof=16,
        expected_pdbqt_atoms=20,
        expected_sdf_atoms=56,
        expected_polar_hydrogens=0,
        expected_nonpolar_hydrogens=0,
    ),
    PdbqtSample(
        label="rigid macrocycle",
        kind=REGISTERED,
        smiles="C1CCCCCCCCCCC1",
        structure_id="STR0006",
        embedding_seed=101,
        ligand_changes={"force_field_optimize": False},
        meeko_changes={"rigid_macrocycles": True},
        expected_sha256="87c13a219871558393495030ad8f327d514d19f35133d6c6c4452c8200808a5b",
        expected_torsdof=0,
        expected_pdbqt_atoms=12,
        expected_sdf_atoms=36,
        expected_polar_hydrogens=0,
        expected_nonpolar_hydrogens=0,
    ),
    PdbqtSample(
        label="control lactate",
        kind=FROZEN_CONTROL,
        smiles=None,
        structure_id="LIG",
        embedding_seed=202,
        ligand_changes={"force_field_optimize": False},
        meeko_changes={},
        expected_sha256="6cc0e56828fb100f8a0b3845e8bfd94b1626749b1b889f8f236c7f49ba538e79",
        expected_torsdof=2,
        expected_pdbqt_atoms=7,
        expected_sdf_atoms=11,
        expected_polar_hydrogens=1,
        expected_nonpolar_hydrogens=0,
    ),
)


def sample_protocol(sample: PdbqtSample) -> dict[str, Any]:
    """Build the protocol of ``sample`` exactly as the M3.3.2 verification built it."""
    protocol = ligand_protocol(**sample.ligand_changes)
    protocol["preparation"]["meeko"].update(sample.meeko_changes)
    return protocol


def prepare_sample(sample: PdbqtSample) -> LigandPreparation:
    """Prepare the one conformer of ``sample`` under its protocol; nothing is written."""
    protocol = sample_protocol(sample)
    if sample.kind == REGISTERED:
        return prepare_ligand(
            protocol,
            registered_source(sample.structure_id),
            embedding_seed=sample.embedding_seed,
            registry=[registry_row(sample.smiles, sample.structure_id)],
        )
    if sample.kind == FROZEN_CONTROL:
        frozen, source = frozen_lactate()
        return prepare_ligand(
            protocol,
            source,
            embedding_seed=sample.embedding_seed,
            frozen_structure=frozen,
        )
    raise ValueError(f"unknown sample kind {sample.kind!r}")


def _changes_text(changes: dict[str, Any]) -> str:
    if not changes:
        return "-"
    return " ".join(f"{key}={value!r}" for key, value in changes.items())


def render_table() -> list[str]:
    """Render the sample table deterministically: header row, then one row per sample.

    Row order follows ``SAMPLES``; the only free choice is the ``-`` placeholder for
    missing SMILES and empty change sets. No timestamps: the observation date lives in the
    module docstring, not in any table.
    """
    header = (
        "| label | kind | smiles | seed | ligand changes | meeko changes "
        "| torsdof | pdbqt atoms | sha256 prefix 16 |"
    )
    rows = [header]
    for sample in SAMPLES:
        rows.append(
            f"| {sample.label} | {sample.kind} | {sample.smiles or '-'} "
            f"| {sample.embedding_seed} | {_changes_text(sample.ligand_changes)} "
            f"| {_changes_text(sample.meeko_changes)} | {sample.expected_torsdof} "
            f"| {sample.expected_pdbqt_atoms} | {sample.expected_sha256[:16]} |"
        )
    return rows
