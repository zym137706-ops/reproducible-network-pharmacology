"""Offline docking preparation libraries: protocol, admission, links, ligand states/conformers.

This package validates researcher protocol input, derives its content identity, replays a G10
review to list included receptor combinations, checks that docking preparation records link
consistently across contracts, resolves ligand states, prepares one conformer per call (M3.2,
returning bytes without writing files), converts one prepared conformer into PDBQT bytes
in memory with the required REMARK records checked (M3.3.2; Meeko is imported lazily only
inside ``rnp.docking.pdbqt``), rebuilds one ligand molecule independently from PDBQT
bytes alone (M3.3.4, ``rnp.docking.rebuild``), and cross-checks the source structure, the
prepared SDF molecule, the written PDBQT, the atom mapping and the independent rebuild under
seven named checks, each with its own verdict, reason codes, differences and evidence
(M3.3.5, ``rnp.docking.crosscheck``), and integrates the ligand preparation, atom mapping,
independent rebuild and cross-check records with original-byte hash checks, full evidence
replay and ``prepared``/``blocked`` status propagation (M3.3.6, ``rnp.docking.integration``).
It enumerates the protein and non-protein chain instances of one explicitly declared assembly
in a verified frozen acquisition (M3.4.2, ``rnp.docking.assembly``), blocking symmetry expansion,
multiple models, missing instances or drifted identity without expanding symmetry or preparing
a receptor, and decides each non-protein component occurrence under the locked protocol from
explicit caller component classes and bound offline rule bytes, separating the native control
and replaying candidates from the frozen inputs (M3.4.3, ``rnp.docking.components``), and
computes in-memory per-residue missing-heavy-atom, alternate-conformer and bound offline
template decisions with full replay from the verified frozen structure and exact rule bytes
(M3.4.4, ``rnp.docking.residues``; ``decided`` is not ``prepared``). It prepares synthetic
receptor bytes, maps atoms, cross-checks outputs and replays all evidence (M3.4.5–M3.4.7).
It builds and replays synthetic search boxes (M3.5). It performs no task generation,
docking execution or disk write, and makes no
scientific, efficacy or experimental confirmation claim.
"""

from .admission import G10Admission, inspect_g10
from .assembly import (
    ASSEMBLY_REASON_CODES,
    ASSEMBLY_WANTED,
    PROTEIN_ENTITY_TYPES,
    AssemblyEnumeration,
    enumerate_admitted_assembly,
    enumerate_assembly,
)
from .components import (
    COMPONENT_CATEGORIES,
    COMPONENT_REASON_CODES,
    COMPONENT_WANTED,
    NON_NATIVE_CATEGORIES,
    ComponentDecisions,
    component_decision_problems,
    decide_admitted_components,
    decide_components,
    replay_component_decisions,
)
from .crosscheck import (
    CHECK_NAMES,
    CHECK_VERDICTS,
    CrossCheck,
    cross_check_ligand,
    cross_check_record_problems,
)
from .integration import (
    LigandIntegration,
    integrate_ligand_preparation,
    replay_ligand_integration,
)
from .ligand import (
    CONFORMER_DERIVATION,
    STATE_DERIVATION,
    FrozenStructure,
    LigandPreparation,
    LigandState,
    conformer_id,
    prepare_conformer,
    prepare_ligand,
    resolve_ligand_state,
)
from .links import LINK_RECORD_SCHEMAS, RECORD_SCHEMAS, check_links
from .mapping import (
    MAPPING_ORIGINS,
    ROLES,
    SOURCE_HYDROGEN_ORIGINS,
    AtomMapping,
    build_atom_mapping,
)
from .pdbqt import DockUnavailable, LigandPdbqt, write_ligand_pdbqt
from .protocol import (
    OVERSIZE_ADVISORY_ANGSTROM,
    OVERSIZE_POLICIES,
    OVERSIZE_ROUNDING,
    PADDING_DEFINITIONS,
    load_protocol,
    oversize_budget,
    protocol_id,
    validate_protocol,
)
from .rebuild import (
    REBUILD_REASON_CODES,
    REBUILD_STATUSES,
    LigandRebuild,
    rebuild_ligand_from_pdbqt,
)
from .receptor import validate_receptor_contract
from .receptor_crosscheck import (
    CROSS_CHECK_NAMES,
    RECEPTOR_CROSS_CHECK_REASON_CODES,
    ReceptorCrossCheck,
    cross_check_receptor_outputs,
)
from .receptor_integration import (
    ReceptorIntegration,
    integrate_receptor_preparation,
    replay_receptor_integration,
)
from .receptor_mapping import (
    RECEPTOR_MAPPING_REASON_CODES,
    ReceptorAtomMapping,
    build_receptor_mapping,
    mapping_snapshot_sha256,
    replay_receptor_mapping,
)
from .receptor_outputs import (
    RECEPTOR_PREPARATION_REASON_CODES,
    ReceptorPreparation,
    prepare_receptor,
    replay_receptor_preparation,
)
from .residues import (
    RESIDUE_REASON_CODES,
    RESIDUE_WANTED,
    ResidueDecisions,
    decide_admitted_residues,
    decide_residues,
    replay_residue_decisions,
    residue_decision_problems,
)
from .search_box import SearchBox, build_search_box, replay_search_box

__all__ = [
    "SearchBox",
    "build_search_box",
    "replay_search_box",
    "ASSEMBLY_REASON_CODES",
    "ASSEMBLY_WANTED",
    "CHECK_NAMES",
    "CHECK_VERDICTS",
    "COMPONENT_CATEGORIES",
    "COMPONENT_REASON_CODES",
    "COMPONENT_WANTED",
    "CONFORMER_DERIVATION",
    "CROSS_CHECK_NAMES",
    "G10Admission",
    "LINK_RECORD_SCHEMAS",
    "MAPPING_ORIGINS",
    "OVERSIZE_ADVISORY_ANGSTROM",
    "OVERSIZE_POLICIES",
    "OVERSIZE_ROUNDING",
    "PADDING_DEFINITIONS",
    "REBUILD_REASON_CODES",
    "REBUILD_STATUSES",
    "RECEPTOR_CROSS_CHECK_REASON_CODES",
    "RECEPTOR_MAPPING_REASON_CODES",
    "RECEPTOR_PREPARATION_REASON_CODES",
    "RECORD_SCHEMAS",
    "RESIDUE_REASON_CODES",
    "RESIDUE_WANTED",
    "ROLES",
    "SOURCE_HYDROGEN_ORIGINS",
    "STATE_DERIVATION",
    "AssemblyEnumeration",
    "AtomMapping",
    "ComponentDecisions",
    "CrossCheck",
    "DockUnavailable",
    "FrozenStructure",
    "LigandIntegration",
    "LigandPdbqt",
    "LigandPreparation",
    "LigandRebuild",
    "LigandState",
    "NON_NATIVE_CATEGORIES",
    "PROTEIN_ENTITY_TYPES",
    "ReceptorAtomMapping",
    "ReceptorCrossCheck",
    "ReceptorIntegration",
    "ReceptorPreparation",
    "ResidueDecisions",
    "build_atom_mapping",
    "build_receptor_mapping",
    "check_links",
    "component_decision_problems",
    "conformer_id",
    "cross_check_ligand",
    "cross_check_receptor_outputs",
    "cross_check_record_problems",
    "decide_admitted_components",
    "decide_admitted_residues",
    "decide_components",
    "decide_residues",
    "enumerate_admitted_assembly",
    "enumerate_assembly",
    "inspect_g10",
    "integrate_ligand_preparation",
    "integrate_receptor_preparation",
    "load_protocol",
    "mapping_snapshot_sha256",
    "oversize_budget",
    "prepare_conformer",
    "prepare_ligand",
    "prepare_receptor",
    "protocol_id",
    "rebuild_ligand_from_pdbqt",
    "replay_component_decisions",
    "replay_ligand_integration",
    "replay_receptor_integration",
    "replay_receptor_mapping",
    "replay_receptor_preparation",
    "replay_residue_decisions",
    "residue_decision_problems",
    "resolve_ligand_state",
    "validate_protocol",
    "validate_receptor_contract",
    "write_ligand_pdbqt",
]
