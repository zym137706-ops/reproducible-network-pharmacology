"""M3.3.3 joint acceptance fixture: seven samples times four merge settings, observed literals.

Everything here is a synthetic engineering fixture, not a G11 scientific decision: the
molecules are the seven replayable M3.3.2 toys (ethanol, fluoroethanol, phenol, butene, a
long chain, a rigid macrocycle and the frozen control lactate) and the merge settings are
the four allowed ``preparation.meeko.merge_these_atom_types`` values (``["H"]``,
``["H", "HD"]``, ``[]``, ``["HD"]``), so the 28 cells reuse exactly the protocol settings
the M3.3.2/M3.3.2.1 acceptance already used. No sample carries unpublished or
patient-derived data.

The expectations are OBSERVED CONSTANTS of the locked dock environment recorded in
``docs/project-plan.zh-CN.md`` (Linux x86_64, CPython 3.12.16, Meeko 0.9.0, RDKit
2026.9.1), observed on 2026-12-27 and written as literals; they are never computed from
the code under test. They pin the behaviour of ``rnp.docking.mapping.build_atom_mapping``
as a regression record, not a scientific value: nothing here claims that a mapped ligand
binds, is active or was validated.

For the default merge setting ``["H"]`` every cell replays the exact M3.3.2 sample
protocol, so its ``pdbqt_sha256`` equals the ``expected_sha256`` of ``dock_pdbqt_samples``
(two of which changed in M3.3.2.1 by double rounding, see that module); the other 21
hashes are new observations of the same environment under the other three merge settings.
``tests/unit/test_docking_mapping_acceptance.py`` asserts that equality so the two
fixtures cannot drift. Two observations are worth reading before comparing rows: samples
without a polar hydrogen give identical PDBQT bytes under ``["H"]`` and ``["H", "HD"]``
(and under ``[]`` and ``["HD"]``), so their cells share a hash by construction; and a
heavy row's ``pdbqt_atom_index`` is Meeko's own numbering of its output tree, which
changes with the hydrogen tree across merge settings (only the rigid macrocycle keeps it)
while every other heavy-row field stays identical -- the structural test pins exactly
that.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from dock_ligand_support import (
    LACTATE_ATOMS,
    frozen_lactate,
    registered_source,
    registry_row,
)
from dock_pdbqt_samples import (
    FROZEN_CONTROL,
    REGISTERED,
    PdbqtSample,
    sample_protocol,
)

from rnp.docking.ligand import LigandPreparation, prepare_ligand
from rnp.docking.mapping import AtomMapping, build_atom_mapping
from rnp.docking.pdbqt import LigandPdbqt, write_ligand_pdbqt

#: The four allowed ``merge_these_atom_types`` settings, in acceptance order.
MERGE_SETTINGS: tuple[tuple[str, ...], ...] = (("H",), ("H", "HD"), (), ("HD",))

#: The full role of a mapping row shortened for the compact literal structures.
ROLE_SHORTS: dict[str, str] = {
    "heavy": "H",
    "retained_polar_hydrogen": "RP",
    "retained_nonpolar_hydrogen": "RN",
    "merged_polar_hydrogen": "MP",
    "merged_nonpolar_hydrogen": "MN",
}

#: The inverse of :data:`ROLE_SHORTS`.
ROLE_SHORT_TO_FULL: dict[str, str] = {short: full for full, short in ROLE_SHORTS.items()}

#: The frozen control's ``_chem_comp_atom`` rows in table order, derived from the same
#: literal :data:`dock_ligand_support.LACTATE_ATOMS` that builds ``frozen_lactate()``.
CONTROL_SOURCE_ATOMS: tuple[tuple[str, str], ...] = tuple(
    (atom_id, symbol) for atom_id, symbol, _, _, _, _ in LACTATE_ATOMS
)


@dataclass(frozen=True)
class MappingExpectation:
    """One observed cell of the joint acceptance grid: one sample, one merge setting.

    ``pdbqt_sha256`` is the full hash of the written PDBQT bytes. The count fields are
    observed role and origin counts of the mapping rows. ``forward`` is one
    ``(pdbqt_atom_index, role_short)`` pair per SDF atom, ``reverse`` one
    ``(sdf_atom_index, role_short, merged_sdf_indices)`` entry per PDBQT atom, and
    ``source_ids``/``ad4`` one value per SDF atom; together they are the readable
    acceptance record of the whole mapping.
    """

    sample_label: str
    merge: tuple[str, ...]
    pdbqt_sha256: str
    pdbqt_atoms: int
    sdf_atoms: int
    heavy: int
    retained_polar: int
    retained_nonpolar: int
    merged_polar: int
    merged_nonpolar: int
    source_hydrogen_rows: int
    equivalent_hydrogen_rows: int
    added_hydrogen_rows: int
    forward: tuple[tuple[int, str], ...]
    reverse: tuple[tuple[int, str, tuple[int, ...]], ...]
    source_ids: tuple[str | None, ...]
    ad4: tuple[str, ...]


def cell_protocol(sample: PdbqtSample, merge: tuple[str, ...]) -> dict[str, Any]:
    """Return ``sample_protocol(sample)`` with the given ``merge_these_atom_types``."""
    protocol = sample_protocol(sample)
    protocol["preparation"]["meeko"]["merge_these_atom_types"] = list(merge)
    return protocol


def prepare_cell(sample: PdbqtSample, merge: tuple[str, ...]) -> LigandPreparation:
    """Prepare the one conformer of ``sample`` under ``cell_protocol(sample, merge)``.

    The preparation record binds the protocol it was prepared under, so a cell with a
    non-default merge setting needs its own preparation; the registered/control branching
    and every input equal ``dock_pdbqt_samples.prepare_sample``.
    """
    protocol = cell_protocol(sample, merge)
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
            protocol, source, embedding_seed=sample.embedding_seed, frozen_structure=frozen
        )
    raise ValueError(f"unknown sample kind {sample.kind!r}")


def build_cell_parts(
    sample: PdbqtSample, merge: tuple[str, ...]
) -> tuple[dict[str, Any], LigandPreparation, LigandPdbqt, AtomMapping]:
    """Prepare, write and map one cell; nothing is written to disk.

    Returns ``(protocol, preparation, pdbqt, mapping)``; the mapping is built from a
    ``written`` PDBQT result only.
    """
    protocol = cell_protocol(sample, merge)
    preparation = prepare_cell(sample, merge)
    pdbqt = write_ligand_pdbqt(protocol, preparation)
    if pdbqt.status != "written":
        raise AssertionError(
            f"cell {sample.label} merge={list(merge)}: PDBQT blocked: {pdbqt.notes}"
        )
    if sample.kind == FROZEN_CONTROL:
        mapping = build_atom_mapping(
            protocol, preparation, pdbqt, source_atoms=CONTROL_SOURCE_ATOMS
        )
    else:
        mapping = build_atom_mapping(protocol, preparation, pdbqt)
    return protocol, preparation, pdbqt, mapping


def build_cell(sample: PdbqtSample, merge: tuple[str, ...]) -> AtomMapping:
    """Build the atom mapping of one acceptance cell."""
    return build_cell_parts(sample, merge)[3]


def render_table() -> list[str]:
    """Render the acceptance table deterministically: header row, then one row per cell.

    Row order follows ``SAMPLES`` then :data:`MERGE_SETTINGS`; ``-`` never appears because
    every column of every cell carries an observed value. No timestamps: the observation
    date lives in the module docstring, not in any table.
    """
    header = (
        "| sample | merge | sdf atoms | pdbqt atoms | heavy | RP | RN | MP | MN "
        "| source H | equiv H | added H | pdbqt sha256 prefix 16 |"
    )
    rows = [header]
    for expectation in EXPECTATIONS:
        rows.append(
            f"| {expectation.sample_label} | {_merge_text(expectation.merge)} "
            f"| {expectation.sdf_atoms} | {expectation.pdbqt_atoms} | {expectation.heavy} "
            f"| {expectation.retained_polar} | {expectation.retained_nonpolar} "
            f"| {expectation.merged_polar} | {expectation.merged_nonpolar} "
            f"| {expectation.source_hydrogen_rows} | {expectation.equivalent_hydrogen_rows} "
            f"| {expectation.added_hydrogen_rows} | {expectation.pdbqt_sha256[:16]} |"
        )
    return rows


def _merge_text(merge: tuple[str, ...]) -> str:
    return "+".join(merge) if merge else "none"


# --- the 28 observed expectations ----------------------------------------------------------------
# OBSERVED LITERALS ONLY: every value below was observed in the locked environment on
# 2026-12-27 (see the module docstring); nothing here is computed from the code under test.
EXPECTATIONS: tuple[MappingExpectation, ...] = (
    MappingExpectation(
        sample_label="ethanol",
        merge=("H",),
        pdbqt_sha256="4f6d7aad8c76038734845c810cf874597df5f39024665dc545c0e2b88e95d244",
        pdbqt_atoms=4,
        sdf_atoms=9,
        heavy=3,
        retained_polar=1,
        retained_nonpolar=0,
        merged_polar=0,
        merged_nonpolar=5,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=6,
        forward=(
            (0, "H"), (1, "H"), (2, "H"), (0, "MN"), (0, "MN"), (0, "MN"), (1, "MN"), (1, "MN"),
            (3, "RP"),
        ),
        reverse=(
            (0, "H", (3, 4, 5)), (1, "H", (6, 7)), (2, "H", ()), (8, "RP", ()),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", None, None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "OA", "H", "H", "H", "H", "H", "HD",
        ),
    ),
    MappingExpectation(
        sample_label="ethanol",
        merge=("H", "HD"),
        pdbqt_sha256="649108e82e4adc0e2c4070e50459475ea554bb5e71f6f9f7a18bf90ba2b570f0",
        pdbqt_atoms=3,
        sdf_atoms=9,
        heavy=3,
        retained_polar=0,
        retained_nonpolar=0,
        merged_polar=1,
        merged_nonpolar=5,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=6,
        forward=(
            (0, "H"), (1, "H"), (2, "H"), (0, "MN"), (0, "MN"), (0, "MN"), (1, "MN"), (1, "MN"),
            (2, "MP"),
        ),
        reverse=(
            (0, "H", (3, 4, 5)), (1, "H", (6, 7)), (2, "H", (8,)),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", None, None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "OA", "H", "H", "H", "H", "H", "HD",
        ),
    ),
    MappingExpectation(
        sample_label="ethanol",
        merge=(),
        pdbqt_sha256="9db85d607315e47da9dac67c21e8150b1d7ada26d8459ac32a4b44d80e606bea",
        pdbqt_atoms=9,
        sdf_atoms=9,
        heavy=3,
        retained_polar=1,
        retained_nonpolar=5,
        merged_polar=0,
        merged_nonpolar=0,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=6,
        forward=(
            (3, "H"), (0, "H"), (7, "H"), (4, "RN"), (5, "RN"), (6, "RN"), (1, "RN"), (2, "RN"),
            (8, "RP"),
        ),
        reverse=(
            (1, "H", ()), (6, "RN", ()), (7, "RN", ()), (0, "H", ()), (3, "RN", ()),
            (4, "RN", ()), (5, "RN", ()), (2, "H", ()), (8, "RP", ()),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", None, None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "OA", "H", "H", "H", "H", "H", "HD",
        ),
    ),
    MappingExpectation(
        sample_label="ethanol",
        merge=("HD",),
        pdbqt_sha256="69963321a711d861e44b91fff7699d0abfae7e240cfb21c4075b11564be2728e",
        pdbqt_atoms=8,
        sdf_atoms=9,
        heavy=3,
        retained_polar=0,
        retained_nonpolar=5,
        merged_polar=1,
        merged_nonpolar=0,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=6,
        forward=(
            (0, "H"), (4, "H"), (5, "H"), (1, "RN"), (2, "RN"), (3, "RN"), (6, "RN"), (7, "RN"),
            (5, "MP"),
        ),
        reverse=(
            (0, "H", ()), (3, "RN", ()), (4, "RN", ()), (5, "RN", ()), (1, "H", ()),
            (2, "H", (8,)), (6, "RN", ()), (7, "RN", ()),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", None, None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "OA", "H", "H", "H", "H", "H", "HD",
        ),
    ),
    MappingExpectation(
        sample_label="fluoroethanol",
        merge=("H",),
        pdbqt_sha256="ab39759ae238864c5661c1ead377d7f8173bd6147487546090fe268fe579fc58",
        pdbqt_atoms=5,
        sdf_atoms=9,
        heavy=4,
        retained_polar=1,
        retained_nonpolar=0,
        merged_polar=0,
        merged_nonpolar=4,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=5,
        forward=(
            (0, "H"), (1, "H"), (2, "H"), (3, "H"), (0, "MN"), (0, "MN"), (0, "MN"), (1, "MN"),
            (4, "RP"),
        ),
        reverse=(
            (0, "H", (4, 5, 6)), (1, "H", (7,)), (2, "H", ()), (3, "H", ()), (8, "RP", ()),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "F", "OA", "H", "H", "H", "H", "HD",
        ),
    ),
    MappingExpectation(
        sample_label="fluoroethanol",
        merge=("H", "HD"),
        pdbqt_sha256="a001e0ae7f7901cb9bf0c61407bd0a80ee95a2387464334af0e550b7b0f64121",
        pdbqt_atoms=4,
        sdf_atoms=9,
        heavy=4,
        retained_polar=0,
        retained_nonpolar=0,
        merged_polar=1,
        merged_nonpolar=4,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=5,
        forward=(
            (0, "H"), (1, "H"), (2, "H"), (3, "H"), (0, "MN"), (0, "MN"), (0, "MN"), (1, "MN"),
            (3, "MP"),
        ),
        reverse=(
            (0, "H", (4, 5, 6)), (1, "H", (7,)), (2, "H", ()), (3, "H", (8,)),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "F", "OA", "H", "H", "H", "H", "HD",
        ),
    ),
    MappingExpectation(
        sample_label="fluoroethanol",
        merge=(),
        pdbqt_sha256="dac5ae083c943756e77c62927327df807f071548003e1fccbb36d2e7a8fcecfb",
        pdbqt_atoms=9,
        sdf_atoms=9,
        heavy=4,
        retained_polar=1,
        retained_nonpolar=4,
        merged_polar=0,
        merged_nonpolar=0,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=5,
        forward=(
            (3, "H"), (0, "H"), (1, "H"), (7, "H"), (4, "RN"), (5, "RN"), (6, "RN"), (2, "RN"),
            (8, "RP"),
        ),
        reverse=(
            (1, "H", ()), (2, "H", ()), (7, "RN", ()), (0, "H", ()), (4, "RN", ()),
            (5, "RN", ()), (6, "RN", ()), (3, "H", ()), (8, "RP", ()),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "F", "OA", "H", "H", "H", "H", "HD",
        ),
    ),
    MappingExpectation(
        sample_label="fluoroethanol",
        merge=("HD",),
        pdbqt_sha256="6c1cbe1a3cbe410e10981d98aa466b82b58289469244720492bdf2c48dd15436",
        pdbqt_atoms=8,
        sdf_atoms=9,
        heavy=4,
        retained_polar=0,
        retained_nonpolar=4,
        merged_polar=1,
        merged_nonpolar=0,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=5,
        forward=(
            (0, "H"), (4, "H"), (5, "H"), (6, "H"), (1, "RN"), (2, "RN"), (3, "RN"), (7, "RN"),
            (6, "MP"),
        ),
        reverse=(
            (0, "H", ()), (4, "RN", ()), (5, "RN", ()), (6, "RN", ()), (1, "H", ()),
            (2, "H", ()), (3, "H", (8,)), (7, "RN", ()),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "F", "OA", "H", "H", "H", "H", "HD",
        ),
    ),
    MappingExpectation(
        sample_label="phenol",
        merge=("H",),
        pdbqt_sha256="0760a212baffe0a65e8054b8fd33160930a0e2f64a6b2a84c020f43d9b9b335e",
        pdbqt_atoms=8,
        sdf_atoms=13,
        heavy=7,
        retained_polar=1,
        retained_nonpolar=0,
        merged_polar=0,
        merged_nonpolar=5,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=6,
        forward=(
            (3, "H"), (4, "H"), (5, "H"), (7, "H"), (6, "H"), (2, "H"), (0, "H"), (3, "MN"),
            (4, "MN"), (5, "MN"), (7, "MN"), (6, "MN"), (1, "RP"),
        ),
        reverse=(
            (6, "H", ()), (12, "RP", ()), (5, "H", ()), (0, "H", (7,)), (1, "H", (8,)),
            (2, "H", (9,)), (4, "H", (11,)), (3, "H", (10,)),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", "idx:4", "idx:5", "idx:6", None, None, None,
            None, None, None,
        ),
        ad4=(
            "A", "A", "A", "A", "A", "A", "OA", "H", "H", "H", "H", "H", "HD",
        ),
    ),
    MappingExpectation(
        sample_label="phenol",
        merge=("H", "HD"),
        pdbqt_sha256="24863e50773a0148119799f7ab64f48a119f65438783a22d31045f6f32a695d3",
        pdbqt_atoms=7,
        sdf_atoms=13,
        heavy=7,
        retained_polar=0,
        retained_nonpolar=0,
        merged_polar=1,
        merged_nonpolar=5,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=6,
        forward=(
            (0, "H"), (1, "H"), (2, "H"), (3, "H"), (4, "H"), (5, "H"), (6, "H"), (0, "MN"),
            (1, "MN"), (2, "MN"), (3, "MN"), (4, "MN"), (6, "MP"),
        ),
        reverse=(
            (0, "H", (7,)), (1, "H", (8,)), (2, "H", (9,)), (3, "H", (10,)), (4, "H", (11,)),
            (5, "H", ()), (6, "H", (12,)),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", "idx:4", "idx:5", "idx:6", None, None, None,
            None, None, None,
        ),
        ad4=(
            "A", "A", "A", "A", "A", "A", "OA", "H", "H", "H", "H", "H", "HD",
        ),
    ),
    MappingExpectation(
        sample_label="phenol",
        merge=(),
        pdbqt_sha256="daa1c1f5352062eda4dc43fd22c957ce5a689c78f04783baf6674d1b0470d526",
        pdbqt_atoms=13,
        sdf_atoms=13,
        heavy=7,
        retained_polar=1,
        retained_nonpolar=5,
        merged_polar=0,
        merged_nonpolar=0,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=6,
        forward=(
            (0, "H"), (1, "H"), (2, "H"), (3, "H"), (4, "H"), (5, "H"), (11, "H"), (6, "RN"),
            (7, "RN"), (8, "RN"), (9, "RN"), (10, "RN"), (12, "RP"),
        ),
        reverse=(
            (0, "H", ()), (1, "H", ()), (2, "H", ()), (3, "H", ()), (4, "H", ()), (5, "H", ()),
            (7, "RN", ()), (8, "RN", ()), (9, "RN", ()), (10, "RN", ()), (11, "RN", ()),
            (6, "H", ()), (12, "RP", ()),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", "idx:4", "idx:5", "idx:6", None, None, None,
            None, None, None,
        ),
        ad4=(
            "A", "A", "A", "A", "A", "A", "OA", "H", "H", "H", "H", "H", "HD",
        ),
    ),
    MappingExpectation(
        sample_label="phenol",
        merge=("HD",),
        pdbqt_sha256="bb48fc1ff85e7cc6d064d32d866a3db443030b782f703a7197c1531fe6ec72cc",
        pdbqt_atoms=12,
        sdf_atoms=13,
        heavy=7,
        retained_polar=0,
        retained_nonpolar=5,
        merged_polar=1,
        merged_nonpolar=0,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=6,
        forward=(
            (0, "H"), (1, "H"), (2, "H"), (3, "H"), (4, "H"), (5, "H"), (6, "H"), (7, "RN"),
            (8, "RN"), (9, "RN"), (10, "RN"), (11, "RN"), (6, "MP"),
        ),
        reverse=(
            (0, "H", ()), (1, "H", ()), (2, "H", ()), (3, "H", ()), (4, "H", ()), (5, "H", ()),
            (6, "H", (12,)), (7, "RN", ()), (8, "RN", ()), (9, "RN", ()), (10, "RN", ()),
            (11, "RN", ()),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", "idx:4", "idx:5", "idx:6", None, None, None,
            None, None, None,
        ),
        ad4=(
            "A", "A", "A", "A", "A", "A", "OA", "H", "H", "H", "H", "H", "HD",
        ),
    ),
    MappingExpectation(
        sample_label="butene",
        merge=("H",),
        pdbqt_sha256="0f3906ddae745c6cbdf62d68fc005b2e2c296a7901b2ec389c0943deded32c4e",
        pdbqt_atoms=4,
        sdf_atoms=12,
        heavy=4,
        retained_polar=0,
        retained_nonpolar=0,
        merged_polar=0,
        merged_nonpolar=8,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=8,
        forward=(
            (0, "H"), (1, "H"), (2, "H"), (3, "H"), (0, "MN"), (0, "MN"), (0, "MN"), (1, "MN"),
            (2, "MN"), (3, "MN"), (3, "MN"), (3, "MN"),
        ),
        reverse=(
            (0, "H", (4, 5, 6)), (1, "H", (7,)), (2, "H", (8,)), (3, "H", (9, 10, 11)),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", None, None, None, None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "C", "C", "H", "H", "H", "H", "H", "H", "H", "H",
        ),
    ),
    MappingExpectation(
        sample_label="butene",
        merge=("H", "HD"),
        pdbqt_sha256="0f3906ddae745c6cbdf62d68fc005b2e2c296a7901b2ec389c0943deded32c4e",
        pdbqt_atoms=4,
        sdf_atoms=12,
        heavy=4,
        retained_polar=0,
        retained_nonpolar=0,
        merged_polar=0,
        merged_nonpolar=8,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=8,
        forward=(
            (0, "H"), (1, "H"), (2, "H"), (3, "H"), (0, "MN"), (0, "MN"), (0, "MN"), (1, "MN"),
            (2, "MN"), (3, "MN"), (3, "MN"), (3, "MN"),
        ),
        reverse=(
            (0, "H", (4, 5, 6)), (1, "H", (7,)), (2, "H", (8,)), (3, "H", (9, 10, 11)),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", None, None, None, None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "C", "C", "H", "H", "H", "H", "H", "H", "H", "H",
        ),
    ),
    MappingExpectation(
        sample_label="butene",
        merge=(),
        pdbqt_sha256="d0769ce97490842c9be8483abe15e59141ec5901f00a08c9b0094d061525bc2a",
        pdbqt_atoms=12,
        sdf_atoms=12,
        heavy=4,
        retained_polar=0,
        retained_nonpolar=8,
        merged_polar=0,
        merged_nonpolar=0,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=8,
        forward=(
            (4, "H"), (0, "H"), (1, "H"), (8, "H"), (5, "RN"), (6, "RN"), (7, "RN"), (2, "RN"),
            (3, "RN"), (9, "RN"), (10, "RN"), (11, "RN"),
        ),
        reverse=(
            (1, "H", ()), (2, "H", ()), (7, "RN", ()), (8, "RN", ()), (0, "H", ()),
            (4, "RN", ()), (5, "RN", ()), (6, "RN", ()), (3, "H", ()), (9, "RN", ()),
            (10, "RN", ()), (11, "RN", ()),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", None, None, None, None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "C", "C", "H", "H", "H", "H", "H", "H", "H", "H",
        ),
    ),
    MappingExpectation(
        sample_label="butene",
        merge=("HD",),
        pdbqt_sha256="d0769ce97490842c9be8483abe15e59141ec5901f00a08c9b0094d061525bc2a",
        pdbqt_atoms=12,
        sdf_atoms=12,
        heavy=4,
        retained_polar=0,
        retained_nonpolar=8,
        merged_polar=0,
        merged_nonpolar=0,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=8,
        forward=(
            (4, "H"), (0, "H"), (1, "H"), (8, "H"), (5, "RN"), (6, "RN"), (7, "RN"), (2, "RN"),
            (3, "RN"), (9, "RN"), (10, "RN"), (11, "RN"),
        ),
        reverse=(
            (1, "H", ()), (2, "H", ()), (7, "RN", ()), (8, "RN", ()), (0, "H", ()),
            (4, "RN", ()), (5, "RN", ()), (6, "RN", ()), (3, "H", ()), (9, "RN", ()),
            (10, "RN", ()), (11, "RN", ()),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", None, None, None, None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "C", "C", "H", "H", "H", "H", "H", "H", "H", "H",
        ),
    ),
    MappingExpectation(
        sample_label="long chain",
        merge=("H",),
        pdbqt_sha256="e8e401727b5c02d7402dc7decfb35248ab6cf6fc9636be311078c8b7ae489ad7",
        pdbqt_atoms=20,
        sdf_atoms=56,
        heavy=20,
        retained_polar=0,
        retained_nonpolar=0,
        merged_polar=0,
        merged_nonpolar=36,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=36,
        forward=(
            (9, "H"), (8, "H"), (7, "H"), (6, "H"), (5, "H"), (4, "H"), (3, "H"), (2, "H"),
            (1, "H"), (0, "H"), (10, "H"), (11, "H"), (12, "H"), (13, "H"), (14, "H"), (15, "H"),
            (16, "H"), (17, "H"), (18, "H"), (19, "H"), (9, "MN"), (9, "MN"), (9, "MN"),
            (8, "MN"), (8, "MN"), (7, "MN"), (7, "MN"), (6, "MN"), (6, "MN"), (5, "MN"),
            (5, "MN"), (4, "MN"), (4, "MN"), (3, "MN"), (3, "MN"), (2, "MN"), (2, "MN"),
            (1, "MN"), (1, "MN"), (0, "MN"), (0, "MN"), (10, "MN"), (10, "MN"), (14, "MN"),
            (14, "MN"), (15, "MN"), (15, "MN"), (16, "MN"), (16, "MN"), (17, "MN"), (17, "MN"),
            (18, "MN"), (18, "MN"), (19, "MN"), (19, "MN"), (19, "MN"),
        ),
        reverse=(
            (9, "H", (39, 40)), (8, "H", (37, 38)), (7, "H", (35, 36)), (6, "H", (33, 34)),
            (5, "H", (31, 32)), (4, "H", (29, 30)), (3, "H", (27, 28)), (2, "H", (25, 26)),
            (1, "H", (23, 24)), (0, "H", (20, 21, 22)), (10, "H", (41, 42)), (11, "H", ()),
            (12, "H", ()), (13, "H", ()), (14, "H", (43, 44)), (15, "H", (45, 46)),
            (16, "H", (47, 48)), (17, "H", (49, 50)), (18, "H", (51, 52)),
            (19, "H", (53, 54, 55)),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", "idx:4", "idx:5", "idx:6", "idx:7", "idx:8",
            "idx:9", "idx:10", "idx:11", "idx:12", "idx:13", "idx:14", "idx:15", "idx:16",
            "idx:17", "idx:18", "idx:19", None, None, None, None, None, None, None, None, None,
            None, None, None, None, None, None, None, None, None, None, None, None, None, None,
            None, None, None, None, None, None, None, None, None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "OA", "OA", "C", "C",
            "C", "C", "C", "C", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H",
            "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H",
            "H", "H", "H", "H", "H", "H",
        ),
    ),
    MappingExpectation(
        sample_label="long chain",
        merge=("H", "HD"),
        pdbqt_sha256="e8e401727b5c02d7402dc7decfb35248ab6cf6fc9636be311078c8b7ae489ad7",
        pdbqt_atoms=20,
        sdf_atoms=56,
        heavy=20,
        retained_polar=0,
        retained_nonpolar=0,
        merged_polar=0,
        merged_nonpolar=36,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=36,
        forward=(
            (9, "H"), (8, "H"), (7, "H"), (6, "H"), (5, "H"), (4, "H"), (3, "H"), (2, "H"),
            (1, "H"), (0, "H"), (10, "H"), (11, "H"), (12, "H"), (13, "H"), (14, "H"), (15, "H"),
            (16, "H"), (17, "H"), (18, "H"), (19, "H"), (9, "MN"), (9, "MN"), (9, "MN"),
            (8, "MN"), (8, "MN"), (7, "MN"), (7, "MN"), (6, "MN"), (6, "MN"), (5, "MN"),
            (5, "MN"), (4, "MN"), (4, "MN"), (3, "MN"), (3, "MN"), (2, "MN"), (2, "MN"),
            (1, "MN"), (1, "MN"), (0, "MN"), (0, "MN"), (10, "MN"), (10, "MN"), (14, "MN"),
            (14, "MN"), (15, "MN"), (15, "MN"), (16, "MN"), (16, "MN"), (17, "MN"), (17, "MN"),
            (18, "MN"), (18, "MN"), (19, "MN"), (19, "MN"), (19, "MN"),
        ),
        reverse=(
            (9, "H", (39, 40)), (8, "H", (37, 38)), (7, "H", (35, 36)), (6, "H", (33, 34)),
            (5, "H", (31, 32)), (4, "H", (29, 30)), (3, "H", (27, 28)), (2, "H", (25, 26)),
            (1, "H", (23, 24)), (0, "H", (20, 21, 22)), (10, "H", (41, 42)), (11, "H", ()),
            (12, "H", ()), (13, "H", ()), (14, "H", (43, 44)), (15, "H", (45, 46)),
            (16, "H", (47, 48)), (17, "H", (49, 50)), (18, "H", (51, 52)),
            (19, "H", (53, 54, 55)),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", "idx:4", "idx:5", "idx:6", "idx:7", "idx:8",
            "idx:9", "idx:10", "idx:11", "idx:12", "idx:13", "idx:14", "idx:15", "idx:16",
            "idx:17", "idx:18", "idx:19", None, None, None, None, None, None, None, None, None,
            None, None, None, None, None, None, None, None, None, None, None, None, None, None,
            None, None, None, None, None, None, None, None, None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "OA", "OA", "C", "C",
            "C", "C", "C", "C", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H",
            "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H",
            "H", "H", "H", "H", "H", "H",
        ),
    ),
    MappingExpectation(
        sample_label="long chain",
        merge=(),
        pdbqt_sha256="57043777a4c638332b1b4b0b043b87effd42b37382b84e66d2074c983ec66742",
        pdbqt_atoms=56,
        sdf_atoms=56,
        heavy=20,
        retained_polar=0,
        retained_nonpolar=36,
        merged_polar=0,
        merged_nonpolar=0,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=36,
        forward=(
            (27, "H"), (24, "H"), (21, "H"), (18, "H"), (15, "H"), (12, "H"), (9, "H"), (6, "H"),
            (3, "H"), (0, "H"), (31, "H"), (34, "H"), (35, "H"), (36, "H"), (37, "H"), (40, "H"),
            (43, "H"), (46, "H"), (49, "H"), (52, "H"), (28, "RN"), (29, "RN"), (30, "RN"),
            (25, "RN"), (26, "RN"), (22, "RN"), (23, "RN"), (19, "RN"), (20, "RN"), (16, "RN"),
            (17, "RN"), (13, "RN"), (14, "RN"), (10, "RN"), (11, "RN"), (7, "RN"), (8, "RN"),
            (4, "RN"), (5, "RN"), (1, "RN"), (2, "RN"), (32, "RN"), (33, "RN"), (38, "RN"),
            (39, "RN"), (41, "RN"), (42, "RN"), (44, "RN"), (45, "RN"), (47, "RN"), (48, "RN"),
            (50, "RN"), (51, "RN"), (53, "RN"), (54, "RN"), (55, "RN"),
        ),
        reverse=(
            (9, "H", ()), (39, "RN", ()), (40, "RN", ()), (8, "H", ()), (37, "RN", ()),
            (38, "RN", ()), (7, "H", ()), (35, "RN", ()), (36, "RN", ()), (6, "H", ()),
            (33, "RN", ()), (34, "RN", ()), (5, "H", ()), (31, "RN", ()), (32, "RN", ()),
            (4, "H", ()), (29, "RN", ()), (30, "RN", ()), (3, "H", ()), (27, "RN", ()),
            (28, "RN", ()), (2, "H", ()), (25, "RN", ()), (26, "RN", ()), (1, "H", ()),
            (23, "RN", ()), (24, "RN", ()), (0, "H", ()), (20, "RN", ()), (21, "RN", ()),
            (22, "RN", ()), (10, "H", ()), (41, "RN", ()), (42, "RN", ()), (11, "H", ()),
            (12, "H", ()), (13, "H", ()), (14, "H", ()), (43, "RN", ()), (44, "RN", ()),
            (15, "H", ()), (45, "RN", ()), (46, "RN", ()), (16, "H", ()), (47, "RN", ()),
            (48, "RN", ()), (17, "H", ()), (49, "RN", ()), (50, "RN", ()), (18, "H", ()),
            (51, "RN", ()), (52, "RN", ()), (19, "H", ()), (53, "RN", ()), (54, "RN", ()),
            (55, "RN", ()),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", "idx:4", "idx:5", "idx:6", "idx:7", "idx:8",
            "idx:9", "idx:10", "idx:11", "idx:12", "idx:13", "idx:14", "idx:15", "idx:16",
            "idx:17", "idx:18", "idx:19", None, None, None, None, None, None, None, None, None,
            None, None, None, None, None, None, None, None, None, None, None, None, None, None,
            None, None, None, None, None, None, None, None, None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "OA", "OA", "C", "C",
            "C", "C", "C", "C", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H",
            "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H",
            "H", "H", "H", "H", "H", "H",
        ),
    ),
    MappingExpectation(
        sample_label="long chain",
        merge=("HD",),
        pdbqt_sha256="57043777a4c638332b1b4b0b043b87effd42b37382b84e66d2074c983ec66742",
        pdbqt_atoms=56,
        sdf_atoms=56,
        heavy=20,
        retained_polar=0,
        retained_nonpolar=36,
        merged_polar=0,
        merged_nonpolar=0,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=36,
        forward=(
            (27, "H"), (24, "H"), (21, "H"), (18, "H"), (15, "H"), (12, "H"), (9, "H"), (6, "H"),
            (3, "H"), (0, "H"), (31, "H"), (34, "H"), (35, "H"), (36, "H"), (37, "H"), (40, "H"),
            (43, "H"), (46, "H"), (49, "H"), (52, "H"), (28, "RN"), (29, "RN"), (30, "RN"),
            (25, "RN"), (26, "RN"), (22, "RN"), (23, "RN"), (19, "RN"), (20, "RN"), (16, "RN"),
            (17, "RN"), (13, "RN"), (14, "RN"), (10, "RN"), (11, "RN"), (7, "RN"), (8, "RN"),
            (4, "RN"), (5, "RN"), (1, "RN"), (2, "RN"), (32, "RN"), (33, "RN"), (38, "RN"),
            (39, "RN"), (41, "RN"), (42, "RN"), (44, "RN"), (45, "RN"), (47, "RN"), (48, "RN"),
            (50, "RN"), (51, "RN"), (53, "RN"), (54, "RN"), (55, "RN"),
        ),
        reverse=(
            (9, "H", ()), (39, "RN", ()), (40, "RN", ()), (8, "H", ()), (37, "RN", ()),
            (38, "RN", ()), (7, "H", ()), (35, "RN", ()), (36, "RN", ()), (6, "H", ()),
            (33, "RN", ()), (34, "RN", ()), (5, "H", ()), (31, "RN", ()), (32, "RN", ()),
            (4, "H", ()), (29, "RN", ()), (30, "RN", ()), (3, "H", ()), (27, "RN", ()),
            (28, "RN", ()), (2, "H", ()), (25, "RN", ()), (26, "RN", ()), (1, "H", ()),
            (23, "RN", ()), (24, "RN", ()), (0, "H", ()), (20, "RN", ()), (21, "RN", ()),
            (22, "RN", ()), (10, "H", ()), (41, "RN", ()), (42, "RN", ()), (11, "H", ()),
            (12, "H", ()), (13, "H", ()), (14, "H", ()), (43, "RN", ()), (44, "RN", ()),
            (15, "H", ()), (45, "RN", ()), (46, "RN", ()), (16, "H", ()), (47, "RN", ()),
            (48, "RN", ()), (17, "H", ()), (49, "RN", ()), (50, "RN", ()), (18, "H", ()),
            (51, "RN", ()), (52, "RN", ()), (19, "H", ()), (53, "RN", ()), (54, "RN", ()),
            (55, "RN", ()),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", "idx:4", "idx:5", "idx:6", "idx:7", "idx:8",
            "idx:9", "idx:10", "idx:11", "idx:12", "idx:13", "idx:14", "idx:15", "idx:16",
            "idx:17", "idx:18", "idx:19", None, None, None, None, None, None, None, None, None,
            None, None, None, None, None, None, None, None, None, None, None, None, None, None,
            None, None, None, None, None, None, None, None, None, None, None, None, None,
        ),
        ad4=(
            "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "OA", "OA", "C", "C",
            "C", "C", "C", "C", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H",
            "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H",
            "H", "H", "H", "H", "H", "H",
        ),
    ),
    MappingExpectation(
        sample_label="rigid macrocycle",
        merge=("H",),
        pdbqt_sha256="87c13a219871558393495030ad8f327d514d19f35133d6c6c4452c8200808a5b",
        pdbqt_atoms=12,
        sdf_atoms=36,
        heavy=12,
        retained_polar=0,
        retained_nonpolar=0,
        merged_polar=0,
        merged_nonpolar=24,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=24,
        forward=(
            (0, "H"), (1, "H"), (2, "H"), (3, "H"), (4, "H"), (5, "H"), (6, "H"), (7, "H"),
            (8, "H"), (9, "H"), (10, "H"), (11, "H"), (0, "MN"), (0, "MN"), (1, "MN"), (1, "MN"),
            (2, "MN"), (2, "MN"), (3, "MN"), (3, "MN"), (4, "MN"), (4, "MN"), (5, "MN"),
            (5, "MN"), (6, "MN"), (6, "MN"), (7, "MN"), (7, "MN"), (8, "MN"), (8, "MN"),
            (9, "MN"), (9, "MN"), (10, "MN"), (10, "MN"), (11, "MN"), (11, "MN"),
        ),
        reverse=(
            (0, "H", (12, 13)), (1, "H", (14, 15)), (2, "H", (16, 17)), (3, "H", (18, 19)),
            (4, "H", (20, 21)), (5, "H", (22, 23)), (6, "H", (24, 25)), (7, "H", (26, 27)),
            (8, "H", (28, 29)), (9, "H", (30, 31)), (10, "H", (32, 33)), (11, "H", (34, 35)),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", "idx:4", "idx:5", "idx:6", "idx:7", "idx:8",
            "idx:9", "idx:10", "idx:11", None, None, None, None, None, None, None, None, None,
            None, None, None, None, None, None, None, None, None, None, None, None, None, None,
            None,
        ),
        ad4=(
            "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "H", "H", "H", "H", "H",
            "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H",
            "H", "H",
        ),
    ),
    MappingExpectation(
        sample_label="rigid macrocycle",
        merge=("H", "HD"),
        pdbqt_sha256="87c13a219871558393495030ad8f327d514d19f35133d6c6c4452c8200808a5b",
        pdbqt_atoms=12,
        sdf_atoms=36,
        heavy=12,
        retained_polar=0,
        retained_nonpolar=0,
        merged_polar=0,
        merged_nonpolar=24,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=24,
        forward=(
            (0, "H"), (1, "H"), (2, "H"), (3, "H"), (4, "H"), (5, "H"), (6, "H"), (7, "H"),
            (8, "H"), (9, "H"), (10, "H"), (11, "H"), (0, "MN"), (0, "MN"), (1, "MN"), (1, "MN"),
            (2, "MN"), (2, "MN"), (3, "MN"), (3, "MN"), (4, "MN"), (4, "MN"), (5, "MN"),
            (5, "MN"), (6, "MN"), (6, "MN"), (7, "MN"), (7, "MN"), (8, "MN"), (8, "MN"),
            (9, "MN"), (9, "MN"), (10, "MN"), (10, "MN"), (11, "MN"), (11, "MN"),
        ),
        reverse=(
            (0, "H", (12, 13)), (1, "H", (14, 15)), (2, "H", (16, 17)), (3, "H", (18, 19)),
            (4, "H", (20, 21)), (5, "H", (22, 23)), (6, "H", (24, 25)), (7, "H", (26, 27)),
            (8, "H", (28, 29)), (9, "H", (30, 31)), (10, "H", (32, 33)), (11, "H", (34, 35)),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", "idx:4", "idx:5", "idx:6", "idx:7", "idx:8",
            "idx:9", "idx:10", "idx:11", None, None, None, None, None, None, None, None, None,
            None, None, None, None, None, None, None, None, None, None, None, None, None, None,
            None,
        ),
        ad4=(
            "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "H", "H", "H", "H", "H",
            "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H",
            "H", "H",
        ),
    ),
    MappingExpectation(
        sample_label="rigid macrocycle",
        merge=(),
        pdbqt_sha256="48878ff64ebd0b53a4761f7621e3a94eea99c8512e22f647f10ad0980725515b",
        pdbqt_atoms=36,
        sdf_atoms=36,
        heavy=12,
        retained_polar=0,
        retained_nonpolar=24,
        merged_polar=0,
        merged_nonpolar=0,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=24,
        forward=(
            (0, "H"), (1, "H"), (2, "H"), (3, "H"), (4, "H"), (5, "H"), (6, "H"), (7, "H"),
            (8, "H"), (9, "H"), (10, "H"), (11, "H"), (12, "RN"), (13, "RN"), (14, "RN"),
            (15, "RN"), (16, "RN"), (17, "RN"), (18, "RN"), (19, "RN"), (20, "RN"), (21, "RN"),
            (22, "RN"), (23, "RN"), (24, "RN"), (25, "RN"), (26, "RN"), (27, "RN"), (28, "RN"),
            (29, "RN"), (30, "RN"), (31, "RN"), (32, "RN"), (33, "RN"), (34, "RN"), (35, "RN"),
        ),
        reverse=(
            (0, "H", ()), (1, "H", ()), (2, "H", ()), (3, "H", ()), (4, "H", ()), (5, "H", ()),
            (6, "H", ()), (7, "H", ()), (8, "H", ()), (9, "H", ()), (10, "H", ()), (11, "H", ()),
            (12, "RN", ()), (13, "RN", ()), (14, "RN", ()), (15, "RN", ()), (16, "RN", ()),
            (17, "RN", ()), (18, "RN", ()), (19, "RN", ()), (20, "RN", ()), (21, "RN", ()),
            (22, "RN", ()), (23, "RN", ()), (24, "RN", ()), (25, "RN", ()), (26, "RN", ()),
            (27, "RN", ()), (28, "RN", ()), (29, "RN", ()), (30, "RN", ()), (31, "RN", ()),
            (32, "RN", ()), (33, "RN", ()), (34, "RN", ()), (35, "RN", ()),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", "idx:4", "idx:5", "idx:6", "idx:7", "idx:8",
            "idx:9", "idx:10", "idx:11", None, None, None, None, None, None, None, None, None,
            None, None, None, None, None, None, None, None, None, None, None, None, None, None,
            None,
        ),
        ad4=(
            "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "H", "H", "H", "H", "H",
            "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H",
            "H", "H",
        ),
    ),
    MappingExpectation(
        sample_label="rigid macrocycle",
        merge=("HD",),
        pdbqt_sha256="48878ff64ebd0b53a4761f7621e3a94eea99c8512e22f647f10ad0980725515b",
        pdbqt_atoms=36,
        sdf_atoms=36,
        heavy=12,
        retained_polar=0,
        retained_nonpolar=24,
        merged_polar=0,
        merged_nonpolar=0,
        source_hydrogen_rows=0,
        equivalent_hydrogen_rows=0,
        added_hydrogen_rows=24,
        forward=(
            (0, "H"), (1, "H"), (2, "H"), (3, "H"), (4, "H"), (5, "H"), (6, "H"), (7, "H"),
            (8, "H"), (9, "H"), (10, "H"), (11, "H"), (12, "RN"), (13, "RN"), (14, "RN"),
            (15, "RN"), (16, "RN"), (17, "RN"), (18, "RN"), (19, "RN"), (20, "RN"), (21, "RN"),
            (22, "RN"), (23, "RN"), (24, "RN"), (25, "RN"), (26, "RN"), (27, "RN"), (28, "RN"),
            (29, "RN"), (30, "RN"), (31, "RN"), (32, "RN"), (33, "RN"), (34, "RN"), (35, "RN"),
        ),
        reverse=(
            (0, "H", ()), (1, "H", ()), (2, "H", ()), (3, "H", ()), (4, "H", ()), (5, "H", ()),
            (6, "H", ()), (7, "H", ()), (8, "H", ()), (9, "H", ()), (10, "H", ()), (11, "H", ()),
            (12, "RN", ()), (13, "RN", ()), (14, "RN", ()), (15, "RN", ()), (16, "RN", ()),
            (17, "RN", ()), (18, "RN", ()), (19, "RN", ()), (20, "RN", ()), (21, "RN", ()),
            (22, "RN", ()), (23, "RN", ()), (24, "RN", ()), (25, "RN", ()), (26, "RN", ()),
            (27, "RN", ()), (28, "RN", ()), (29, "RN", ()), (30, "RN", ()), (31, "RN", ()),
            (32, "RN", ()), (33, "RN", ()), (34, "RN", ()), (35, "RN", ()),
        ),
        source_ids=(
            "idx:0", "idx:1", "idx:2", "idx:3", "idx:4", "idx:5", "idx:6", "idx:7", "idx:8",
            "idx:9", "idx:10", "idx:11", None, None, None, None, None, None, None, None, None,
            None, None, None, None, None, None, None, None, None, None, None, None, None, None,
            None,
        ),
        ad4=(
            "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "H", "H", "H", "H", "H",
            "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H",
            "H", "H",
        ),
    ),
    MappingExpectation(
        sample_label="control lactate",
        merge=("H",),
        pdbqt_sha256="6cc0e56828fb100f8a0b3845e8bfd94b1626749b1b889f8f236c7f49ba538e79",
        pdbqt_atoms=7,
        sdf_atoms=11,
        heavy=6,
        retained_polar=1,
        retained_nonpolar=0,
        merged_polar=0,
        merged_nonpolar=4,
        source_hydrogen_rows=2,
        equivalent_hydrogen_rows=3,
        added_hydrogen_rows=0,
        forward=(
            (0, "H"), (1, "H"), (2, "H"), (4, "H"), (5, "H"), (6, "H"), (0, "MN"), (0, "MN"),
            (0, "MN"), (1, "MN"), (3, "RP"),
        ),
        reverse=(
            (0, "H", (6, 7, 8)), (1, "H", (9,)), (2, "H", ()), (10, "RP", ()), (3, "H", ()),
            (4, "H", ()), (5, "H", ()),
        ),
        source_ids=(
            "C1", "C2", "O1", "C3", "O2", "O3", "H1", "H2", "H3", "H4", "H5",
        ),
        ad4=(
            "C", "C", "OA", "C", "OA", "OA", "H", "H", "H", "H", "HD",
        ),
    ),
    MappingExpectation(
        sample_label="control lactate",
        merge=("H", "HD"),
        pdbqt_sha256="d2427581d7a95150d7852c964f95ecad79540a0e16728a420e5a3746cc7411a7",
        pdbqt_atoms=6,
        sdf_atoms=11,
        heavy=6,
        retained_polar=0,
        retained_nonpolar=0,
        merged_polar=1,
        merged_nonpolar=4,
        source_hydrogen_rows=2,
        equivalent_hydrogen_rows=3,
        added_hydrogen_rows=0,
        forward=(
            (4, "H"), (3, "H"), (5, "H"), (0, "H"), (1, "H"), (2, "H"), (4, "MN"), (4, "MN"),
            (4, "MN"), (3, "MN"), (5, "MP"),
        ),
        reverse=(
            (3, "H", ()), (4, "H", ()), (5, "H", ()), (1, "H", (9,)), (0, "H", (6, 7, 8)),
            (2, "H", (10,)),
        ),
        source_ids=(
            "C1", "C2", "O1", "C3", "O2", "O3", "H1", "H2", "H3", "H4", "H5",
        ),
        ad4=(
            "C", "C", "OA", "C", "OA", "OA", "H", "H", "H", "H", "HD",
        ),
    ),
    MappingExpectation(
        sample_label="control lactate",
        merge=(),
        pdbqt_sha256="671a79e45cb933a36aa4efaab481062bb8c9c57a687b787ab15a6419a483dbaf",
        pdbqt_atoms=11,
        sdf_atoms=11,
        heavy=6,
        retained_polar=1,
        retained_nonpolar=4,
        merged_polar=0,
        merged_nonpolar=0,
        source_hydrogen_rows=2,
        equivalent_hydrogen_rows=3,
        added_hydrogen_rows=0,
        forward=(
            (2, "H"), (0, "H"), (6, "H"), (8, "H"), (9, "H"), (10, "H"), (3, "RN"), (4, "RN"),
            (5, "RN"), (1, "RN"), (7, "RP"),
        ),
        reverse=(
            (1, "H", ()), (9, "RN", ()), (0, "H", ()), (6, "RN", ()), (7, "RN", ()),
            (8, "RN", ()), (2, "H", ()), (10, "RP", ()), (3, "H", ()), (4, "H", ()),
            (5, "H", ()),
        ),
        source_ids=(
            "C1", "C2", "O1", "C3", "O2", "O3", "H1", "H2", "H3", "H4", "H5",
        ),
        ad4=(
            "C", "C", "OA", "C", "OA", "OA", "H", "H", "H", "H", "HD",
        ),
    ),
    MappingExpectation(
        sample_label="control lactate",
        merge=("HD",),
        pdbqt_sha256="d2861c0078e798a6995dca4bf3e9ad5eb6df67dc0cd2684227ad30b52679a451",
        pdbqt_atoms=10,
        sdf_atoms=11,
        heavy=6,
        retained_polar=0,
        retained_nonpolar=4,
        merged_polar=1,
        merged_nonpolar=0,
        source_hydrogen_rows=2,
        equivalent_hydrogen_rows=3,
        added_hydrogen_rows=0,
        forward=(
            (3, "H"), (0, "H"), (1, "H"), (7, "H"), (8, "H"), (9, "H"), (4, "RN"), (5, "RN"),
            (6, "RN"), (2, "RN"), (1, "MP"),
        ),
        reverse=(
            (1, "H", ()), (2, "H", (10,)), (9, "RN", ()), (0, "H", ()), (6, "RN", ()),
            (7, "RN", ()), (8, "RN", ()), (3, "H", ()), (4, "H", ()), (5, "H", ()),
        ),
        source_ids=(
            "C1", "C2", "O1", "C3", "O2", "O3", "H1", "H2", "H3", "H4", "H5",
        ),
        ad4=(
            "C", "C", "OA", "C", "OA", "OA", "H", "H", "H", "H", "HD",
        ),
    ),
)
